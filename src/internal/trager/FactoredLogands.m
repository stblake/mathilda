(* ::Package:: *)

(* ========================================================================== *)
(* FactoredLogands.m -- orbit logands as products of small factors, for       *)
(*                      answers that machine arithmetic can evaluate.         *)
(*                                                                            *)
(* The orbit construction (TragerLogTerms.m, tragerOrbitLogTerms) answers     *)
(*     (1/(m N)) RootSum[q, # Log[U(#)] &],                                    *)
(* U a generator of N delta, delta = m Delta(gamma) - kappa (x - c)_0 when    *)
(* there is no frame over Q.  U has a zero of order m N at every place of     *)
(* Delta(gamma).  When such a place lies over a REAL pole x0 of f, the value  *)
(* of U there is the small difference of large monomials: on                  *)
(*     (4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))   (SI II, Chapter 15)        *)
(* m N = 12, and at x = -1.2, 0.13 from x0 = -(4/3)^(1/4), U(gamma) is 2e-15  *)
(* against monomials of 7e11: machine arithmetic returns it with a relative   *)
(* error of 20, and the answer is wrong in its first digit near +-x0.         *)
(*                                                                            *)
(* The cure is a generator kept as a product Prod h_k^(e_k) of factors with   *)
(* zeros of low order, each its own logarithm: N delta reached by doubling    *)
(* and adding in the Jacobian, the principal factor of each reduction its     *)
(* own logand -- Miller's algorithm (V. S. Miller, "The Weil pairing, and its *)
(* efficient calculation", J. Cryptology 17 (2004) 235-261), on the reduced   *)
(* classes of Jacobian.m.  The exponents carry the multiplicity N; a factor   *)
(* vanishes simply on Delta(gamma).                                            *)
(*                                                                            *)
(* Frame.  The reduced classes need a place of degree 1 that is the only one  *)
(* over t = Infinity (Jacobian.m).  Over Q the curve Y^4 = (1 + x^2)^3 has    *)
(* none: G has no rational root and gcd(deg G, m) = 2.  Two characteristic-0  *)
(* frames were considered.  (a) A split frame over an ordinary point x = c:   *)
(* its base divisor (x - c)_0 has degree m, so delta keeps the coefficient m  *)
(* on Delta(gamma) -- the zero of order m N is what it should remove.  (b) A  *)
(* root a of G of multiplicity prime to m, adjoined to the orbit field:       *)
(* L = K(a), K = Q(gamma).  Over L the place P_a over x = a is rational and   *)
(* totally ramified, so delta_L = Delta(gamma) - kappa P_a has degree 0, the  *)
(* coefficient 1 on Delta(gamma), and the frame of Jacobian.m at a (the       *)
(* integral basis of the frame from G's squarefree decomposition over Q,      *)
(* frameBasisFromRational).  (b) is taken.  If N_L delta_L = div(U_L), the    *)
(* norm U = N_{L/K}(U_L) generates N_L (d Delta(gamma) - kappa Sum_s P_s(a)),  *)
(* d = [L : K]; the places over the roots of G carry residue -kappa N_L times *)
(* the trace of gamma over the orbit, zero, so                                *)
(*     Sum_gamma gamma/(d N_L) Log[U(gamma)]                                   *)
(*       = Sum_k (e_k/(d N_L)) RootSum[q, # Log[N(h_k)(#)] &]                  *)
(* has the residues of the remainder -- verified exactly by the caller        *)
(* (kauersResidual).  Here d <= 2 (a rational root, or a root of a quadratic  *)
(* factor of G: N(h) = h0^2 - g1 h0 h1 + g0 h1^2 for h = h0 + h1 a over K,     *)
(* g = T^2 + g1 T + g0); a curve with neither keeps the single logand.        *)
(*                                                                            *)
(* Normal form of a factor.  Two things are needed beyond the factorisation,  *)
(* both measured on the example (without them the factored form was no       *)
(* better than the single logand, 2e-4 at x = -1.084):                        *)
(*  - the denominator of the logand over Q[x] is the NORM of its denominator  *)
(*    over K; for a conjugate gamma' it vanishes where the numerator does,    *)
(*    a removable 0/0 at the real poles.  The common factor over K of the     *)
(*    denominator and the numerator's coefficients is cancelled.              *)
(*  - the logand is made monic over K (in x, then Y): Log[c(gamma) u] -        *)
(*    Log[u] is constant for c in K, and the scaled coefficients are moderate *)
(*    at every root, where the raw ones carried gamma^j times large integers  *)
(*    (a relative error of 1e-8 at the roots of modulus 1).                   *)
(* With both the factored log part evaluates to 1e-10 in machine arithmetic   *)
(* on [-3, 3], to 1e-9 at 1e-4 from the poles.                                 *)
(*                                                                            *)
(* When.  The factored form costs a second integration, so it is tried only *)
(* when the single-logand answer is badly conditioned (answerDigitsLost, a   *)
(* cheap deterministic measure: machine against 30-digit evaluation at       *)
(* rational points 1/100 and 1/10 from the real poles and branch points of f *)
(* and at six fixed points), more than tragerOption["FactoredLogandsDigits"] *)
(* (8: E1 of SI II loses 7, i.e. keeps 1e-9, and its factored run is 60 s   *)
(* for nothing) digits lost, and taken only when the factored answer is not, *)
(* verifies                                                                   *)
(* and jumps no more (factoredAlternative).  The constants are tried first:  *)
(* the real form spells a small root of the residue polynomial by radicals   *)
(* that cancel (-249003 + 143762 Sqrt[3] = 0.088), which stableConstants      *)
(* rewrites by the conjugate; when that alone suffices there is no second    *)
(* integration.  Every other answer is unchanged                              *)
(* (tragerOption["FactoredLogands"] -> False turns all of it off).            *)
(*                                                                            *)
(* Presentation.  The passes that make the answer readable must not multiply *)
(* the factors back together.  In the second integration (tragerFactoredMode)*)
(* combineLogs merges only logarithms whose coefficients are equal up to     *)
(* sign (the conjugate pairs that become ArcTanh and ArcTan), never factors  *)
(* whose exponents are rational multiples of each other, and offers no       *)
(* integer multiples to the ArcTan addition formula; and every pass of the   *)
(* presentation is kept only when it loses no digits its input kept         *)
(* (factoredPresentable) -- canonicalLogands, which writes N/D as N D'/Norm(D)*)
(* with a removable 0/0 at the poles, is the one that fails on the example.  *)
(* The real form, ArcTanh pairs, half angles and the continuity repair apply *)
(* to each factor as before; the answer is verified (PossibleZeroQ) and has  *)
(* no real jumps.                                                             *)
(*                                                                            *)
(* On the example: 2511 leaves (3305 before), 56 s (20 s), at most 2e-9 off  *)
(* in machine arithmetic on [-3, 3] away from 0.001 of the poles (1e-1).      *)
(* ========================================================================== *)

tragerOption["FactoredLogands"] = True;
tragerOption["FactoredLogandsDigits"] = 8;
(* The second integration is given up once its form exceeds this many times    *)
(* the leaves of the answer it would replace (and 3000): on x/((x^3 - 4)      *)
(* Sqrt[x^3 - 1]) the factored real form had 5949 leaves against 273, its     *)
(* presentation took 14 of the 18 s, and it was not taken in the end.         *)
tragerOption["FactoredLogandsGrowth"] = 10;
tragerFactoredLimit::usage = "tragerFactoredLimit is the largest LeafCount of a form of the factored answer that factoredPresentable works on (set by factoredAlternative; Infinity outside it).";
tragerFactoredLimit = Infinity;

tragerFactoredMode::usage = "tragerFactoredMode (default False) is True during the second integration of TragerIntegrate that asks the orbit construction for factored logands (tragerOrbitLogTerms calls factoredOrbitGroup) and the presentation to keep them apart (FactoredLogands.m).";
tragerFactoredMode = False;

tragerFactorableSeen::usage = "tragerFactorableSeen is set to True (in the Block of TragerIntegrate, default False) by tragerOrbitLogTerms when an orbit class of the integration could be factored (a residue factor of degree >= 2 over Q and a frame root of G, factoredFrameRoot): factoredAlternative integrates a second time only then.";
tragerFactorableSeen = False;

integralRootScale::usage = "integralRootScale[q, Z] is the least positive integer L such that L gamma is an algebraic integer for the roots gamma of the monic polynomial q(Z) over Q: L^i c_(d-i) integral for every coefficient c_(d-i) of Z^(d-i).";
integralRootScale[q_, Z_Symbol] := Module[{cs = CoefficientList[q, Z], d, pr, L = 1, e},
  d = Length[cs] - 1;
  pr = DeleteCases[DeleteDuplicates[Join @@ (First /@ FactorInteger[Denominator[#]] & /@ Select[cs, # =!= 0 &])], 1];
  Do[e = Max[Table[If[cs[[i + 1]] === 0 || i === d, 0,
        Ceiling[IntegerExponent[Denominator[cs[[i + 1]]], pp]/(d - i)]], {i, 0, d}]];
    L = L pp^e, {pp, pr}];
  L];

factoredFrameRoot::usage = "factoredFrameRoot[B] is the factor g(T) over Q (monic, degree 1 or 2, the least degree first) of the radicand G of the radical record B whose multiplicity is prime to m: its roots are the centres of the reduced frame over K(a) (FactoredLogands.m). None when G has no such factor.";
factoredFrameRoot[B_Association] := Module[{x = B["x"], fl, T = Unique["Trager`Private`fT"]},
  If[generalCurveQ[B], Return[None, Module]];
  fl = Select[FactorList[B["G"]], !FreeQ[#[[1]], x] && Exponent[#[[1]], x] <= 2 && GCD[#[[2]], B["m"]] === 1 &];
  If[fl === {}, Return[None, Module]];
  fl = SortBy[fl, Exponent[#[[1]], x] &];
  With[{g = fl[[1, 1]]}, Expand[g/Coefficient[g, x, Exponent[g, x]]]]];

factoredFrame::usage = "factoredFrame[ctx, qm] is the field data of the factored orbit construction for the residue factor qm(Z): <|\"K\" -> K = Q(w), w = L gamma integral (integralRootScale), \"L\" -> L, \"F\" -> the field of the frame (K itself for a rational frame root, else K(a) = Q(psi) by extendFieldByRoot), \"gamma\" -> gamma in it, \"alpha\" -> the frame root a in it, \"g\" -> {g0, g1} (a^2 + g1 a + g0 = 0; None for a rational root), \"rows\" -> {A_k, B_k} with psi^k = A_k + B_k a over K|>, or None when G has no factor of degree <= 2 prime to m (factoredFrameRoot).";
factoredFrame[ctx_Association, qm_] := Module[
  {B = ctx["B"], Z = ctx["Z"], x, g, L, w = Unique["Trager`Private`fw"], K, K2, T = Unique["Trager`Private`fT"],
   cc, beta, gamma2, g0, g1, n, rows, A, Bc, psi},
  x = B["x"];
  g = factoredFrameRoot[B];
  If[g === None, Return[None, Module]];
  L = integralRootScale[qm, Z];
  K = extField[w, Expand[L^Exponent[qm, Z] (qm /. Z -> w/L)]];
  If[Exponent[g, x] === 1,
    Return[<|"K" -> K, "L" -> L, "F" -> K, "gamma" -> kc[K, w/L], "alpha" -> -Coefficient[g, x, 0], "g" -> None|>, Module]];
  g0 = Coefficient[g, x, 0]; g1 = Coefficient[g, x, 1];
  K2 = extendFieldByRoot[K, g /. x -> T, T];
  psi = K2["t"];
  (* the generator psi = a + c w of K(a): c is the shift extendFieldByRoot took *)
  cc = SelectFirst[{1, -1, 2, -2, 3, -3, 4, -4, 5, -5}, kc[K2, (g /. x -> (psi - # K2["embed"]))] === 0 &, None];
  If[cc === None, throwInternal["factoredFrameShift"]];
  beta = kc[K2, psi - cc K2["embed"]];
  gamma2 = kc[K2, K2["embed"]/L];
  (* psi^k = A_k + B_k a over K, a^2 = -g1 a - g0 *)
  n = Exponent[K2["mu"], psi];
  rows = NestList[Function[ab, {kc[K, cc w ab[[1]] - g0 ab[[2]]], kc[K, ab[[1]] + cc w ab[[2]] - g1 ab[[2]]]}], {1, 0}, n - 1];
  <|"K" -> K, "L" -> L, "F" -> K2, "gamma" -> gamma2, "alpha" -> beta, "g" -> {g0, g1}, "rows" -> rows|>];

factoredNorm::usage = "factoredNorm[fd, B, u] is the norm from K(a) to K of the element u of the function field: u itself (over K) for a rational frame root, else u0^2 - g1 u0 u1 + g0 u1^2 for u = {u0, u1} = u0 + u1 a (factoredFromFrame), a^2 + g1 a + g0 = 0.";
factoredNorm[fd_Association, B_Association, u_List] := Module[{K = fd["K"], g0, g1},
  If[fd["g"] === None, Return[u, Module]];
  {g0, g1} = fd["g"];
  afPlus[K, afMinus[K, afTimes[K, B, u[[1]], u[[1]]], afScale[K, g1, afTimes[K, B, u[[1]], u[[2]]]]],
    afScale[K, g0, afTimes[K, B, u[[2]], u[[2]]]]]];

normalizeLogand::usage = "normalizeLogand[K, B, u, Y] is the logand of the element u (coordinates over K = Q(w)) as an expression num/den in x, the symbol Y and w, in the normal form FactoredLogands.m needs for machine evaluation at every conjugate of w: the common factor over K of the denominator and of the coefficients of the numerator in Y cancelled (no removable 0/0 at the poles of a conjugate), numerator and denominator each made monic over K (lexicographically leading coefficient in x, then Y, equal to 1). Log of the result differs from Log[u] by a constant.";
normalizeLogand[K_Association, B_Association, u_List, Y_Symbol] := Module[{x = B["x"], t, num, den, cs, g, lc},
  t = Together[afToY[B, u, Y]];
  num = kc[K, Expand[Numerator[t]]]; den = kc[K, Expand[Denominator[t]]];
  cs = CoefficientList[num, Y];
  g = den;
  Do[If[kDeg[K, g, x] > 0 && c =!= 0, g = kGCD[K, g, kc[K, c], x]], {c, cs}];
  If[kDeg[K, g, x] > 0,
    num = kc[K, Total[MapIndexed[kExactQuo[K, kc[K, #1], g, x] Y^(#2[[1]] - 1) &, cs]]];
    den = kExactQuo[K, den, g, x]];
  lc = Last[SortBy[CoefficientRules[num, {x, Y}], First]][[2]];
  num = kc[K, num kInv[K, kc[K, lc]]];
  lc = Last[SortBy[CoefficientRules[den, {x, Y}], First]][[2]];
  den = kc[K, den kInv[K, kc[K, lc]]];
  num/den];

factoredFromFrame::usage = "factoredFromFrame[fd, fr, B, h] is the element h of the frame fr (coordinates over K(a) in t = 1/(x - a), Yt = Y/(x - a)^k) on the working basis B: over K itself for a rational frame root (frameToX), else as {u0, u1} with h = u0 + u1 a, u0 and u1 over K. Every scalar of K(a) is split as A + B a over K first (factoredSplitScalar), and the frame is left with a kept as a symbol: 1/(x - a) = (x - a')/g(x), a' = -g1 - a, and a denominator D0 + D1 a times its conjugate is the norm D0^2 - g1 D0 D1 + g0 D1^2. No arithmetic over K(a) itself, whose generator has coefficients of 40 digits at degree 16 (rc over it, with its norms, took minutes for one factor).";
factoredFromFrame[fd_Association, fr_Association, B_Association, h_List] := Module[
  {K = fd["K"], F = fd["F"], x = B["x"], t = fr["t"], m = B["m"], k = fr["k"], aa = Unique["Trager`Private`fa"],
   Yw = Unique["Trager`Private`fYw"], g0, g1, gx, inv, split, red, coord, u0, u1},
  If[fd["g"] === None,
    Return[With[{Yt = Unique["Trager`Private`fYt"]}, afFromY[F, B, Together[frameToX[fr, afToY[fr["B"], h, Yt], Yt, Yw]], Yw]], Module]];
  {g0, g1} = fd["g"];
  gx = x^2 + g1 x + g0;
  inv = (x + g1 + aa)/gx;
  (* a polynomial in t over K(a) as a polynomial in t and aa over K *)
  split[p_] := Module[{cl = CoefficientList[kc[F, Expand[p]], t]},
    Total[MapIndexed[With[{ab = factoredSplitScalar[fd, #1]}, (ab[[1]] + ab[[2]] aa) t^(#2[[1]] - 1)] &, cl]]];
  (* reduce modulo g(aa) and the minimal polynomial of K *)
  red[e_] := kc[K, PolynomialRemainder[Expand[e], aa^2 + g1 aa + g0, aa]];
  coord[i_] := Module[{c = h[[i + 1]], nd, num, den, N0, D0, Dc, cj, e},
    If[TrueQ[c === 0], Return[{0, 0}, Module]];
    nd = rcNumDen[F, c];
    (* c(t) Yt^i / dt_i(t) at t = inv, Yt = Y inv^k; den(t) over Q *)
    num = split[nd[[1]]] /. t -> inv;
    den = (nd[[2]] split[fr["B"]["d"][[i + 1]]]) /. t -> inv;
    e = Together[num inv^(k i)/den];
    N0 = red[Numerator[e]]; D0 = red[Denominator[e]];
    (* the denominator free of aa: times its conjugate *)
    If[!FreeQ[D0, aa],
      With[{d0 = Coefficient[D0, aa, 0], d1 = Coefficient[D0, aa, 1]},
        cj = d0 - g1 d1 - d1 aa;
        N0 = red[N0 cj]; D0 = kc[K, Expand[d0^2 - g1 d0 d1 + g0 d1^2]]]];
    (* the coordinate on w_i = Y^i/d_i(x) *)
    {rc[K, Coefficient[N0, aa, 0] B["d"][[i + 1]]/D0], rc[K, Coefficient[N0, aa, 1] B["d"][[i + 1]]/D0]}];
  {u0, u1} = Transpose[Table[coord[i], {i, 0, m - 1}]];
  {u0, u1}];

factoredSplitScalar::usage = "factoredSplitScalar[fd, s] is {A, B} over K with s = A + B a for the scalar s of the frame field K(a) (a polynomial in its generator psi): Sum s_k psi^k with psi^k = A_k + B_k a (fd[\"rows\"]).";
factoredSplitScalar[fd_Association, s_] := Module[{v = PadRight[CoefficientList[kc[fd["F"], s], fd["F"]["t"]], Length[fd["rows"]]]},
  {kc[fd["K"], v . fd["rows"][[All, 1]]], kc[fd["K"], v . fd["rows"][[All, 2]]]}];

factoredOrbitGroup::usage = "factoredOrbitGroup[ctx, qm, cs] is the factored logarithmic part of the orbit class of the residue factor qm with the rational multiples cs of its root (orbitScaleGroups): {{qm, k, p}, ...} in the format of tragerOrbitLogTerms, one term per factor h of a Miller-style generator of N_L delta_L over the frame field L = K(a) (see the file header), p the normalised (normalizeLogand) norm of h written in the root symbol Z of qm; $Failed when the curve has no frame root of degree <= 2 or delta_L has no principal multiple (the caller keeps the single logand).";
factoredOrbitGroup[ctx0_Association, qm_, cs_List] := Module[
  {B = ctx0["B"], Z = ctx0["Z"], fd, F, gs, kappas, Lc, bs, spec, octx, Nq, terms, d, out, w},
  fd = factoredFrame[ctx0, qm];
  If[fd === None, Return[$Failed, Module]];
  F = fd["F"];
  gs = kc[F, # fd["gamma"]] & /@ cs;
  kappas = idealDegree[F, B, residueIdeal[F, B, #, ctx0["N"], ctx0["Ep"], ctx0["Bp"]]] & /@ gs;
  Lc = LCM @@ (Denominator /@ cs); bs = Lc cs;
  spec = <|"res" -> gs, "b" -> bs, "ref" -> {"Pinf", -bs . kappas}|>;
  octx = Join[ctx0, <|"F" -> F, "residues" -> gs, "alpha" -> fd["alpha"], "refc" -> None|>];
  Nq = torsionOrderSpec[octx, spec];
  (* every class operation by reduction, every principal factor kept *)
  (* every class operation by reduction (Jacobian.m), every principal factor
     kept: Nq delta + div(Prod h^e) = 0, so Prod h^(-e) generates Nq delta *)
  terms = Module[{fr, Jn, c1, cN},
    fr = jacFrame[F, B["m"], B["G"], rc[F, ctx0["N"]/ctx0["E"]], B["x"], fd["alpha"]];
    Jn = specFrameIdeal[F, fr, spec, Identity];
    c1 = jacClass[F, fr["B"], Jn[[1]], Jn[[2]], True];
    cN = If[Nq === 1, c1, jacMultiple[F, fr["B"], c1, Nq, True]];
    If[!jacZeroQ[cN], $Failed, {-#[[2]], factoredFromFrame[fd, fr, B, #[[1]]]} & /@ cN["H"]]];
  tragerVerbose[1, "factored orbit logands (factoredOrbitGroup, Miller's doubling and adding)", "frame root" -> factoredFrameRoot[B],
    "field" -> {"degree", Exponent[F["mu"], F["t"]]}, "order N" -> Nq,
    "factors" -> If[ListQ[terms], Length[terms], terms]];
  If[!ListQ[terms] || terms === {}, Return[$Failed, Module]];
  d = If[fd["g"] === None, 1, 2];
  w = fd["K"]["t"];
  out = Map[Function[tm,
      {qm, d Lc Nq/tm[[1]],
       normalizeLogand[fd["K"], B, factoredNorm[fd, B, tm[[2]]], ctx0["Ysym"]] /. w -> fd["L"] Z}],
    terms];
  out];

(* -------------------------------------------------------------------------- *)
(* The decision: a cheap, deterministic conditioning measure.                 *)
(* -------------------------------------------------------------------------- *)

answerSamplePoints::usage = "answerSamplePoints[f, x] is the list of rational sample points of answerDigitsLost: x0 +- 1/100 and x0 +- 1/10 for every real root x0 of the polynomial factors of the denominator of f (its poles and branch points; x0 rounded to a rational within 10^-8), at most 16 of them, the nearest the real poles first, and the fixed points -3, -2, -1/2, 1/3, 3/2, 5/2.";
answerSamplePoints[f_, x_Symbol] := Module[{d, facs, polys, rts, near},
  (* the poles of the rational part (the radicals set to 1) and the radicands *)
  d = Denominator[Together[f /. Power[b_, _Rational] /; !FreeQ[b, x] :> 1]];
  facs = Join[{d}, Cases[f, Power[b_, _Rational] /; !FreeQ[b, x] :> b, {0, Infinity}]];
  polys = Select[First /@ Flatten[FactorList /@ Select[facs, PolynomialQ[#, x] &], 1], PolynomialQ[#, x] && !FreeQ[#, x] &];
  rts = Quiet[Flatten[Function[p, N[x /. NSolve[p == 0, x]]] /@ DeleteDuplicates[polys]]];
  rts = Rationalize[Re[#], 10^-8] & /@ Select[rts, NumericQ[#] && Abs[Im[#]] < 10^-9 &];
  near = Take[Flatten[Table[r0 + dx, {r0, Sort[DeleteDuplicates[rts]]}, {dx, {-1/100, 1/100, -1/10, 1/10}}]], UpTo[16]];
  DeleteDuplicates[Join[near, {-3, -2, -1/2, 1/3, 3/2, 5/2}]]];

radicandSaturatedQ::usage = "radicandSaturatedQ[f, x, p0] is True when, at the rational sample point p0, a polynomial radicand R of f differs from its nonzero value at a rational number r0 with |p0 - r0| <= 1/10 (a pole p0 was taken beside) by less than 10^-d |R[r0]|, d = tragerOption[\"FactoredLogandsDigits\"]: machine arithmetic has then rounded that many digits of x out of the radical itself (1 + x^12 at x = 1/100 is 1.), so every antiderivative written in the radical loses them, however its logands are factored.";
radicandSaturatedQ[f_, x_Symbol, p0_] := With[{near = {p0 - 1/100, p0 + 1/100, p0 - 1/10, p0 + 1/10},
    rads = Select[DeleteDuplicates[Cases[f, Power[b_, _Rational] /; !FreeQ[b, x] :> b, {0, Infinity}]], PolynomialQ[#, x] &],
    den = Denominator[Together[f /. Power[b_, _Rational] /; !FreeQ[b, x] :> 1]]},
  AnyTrue[near, Function[r0, (den /. x -> r0) === 0 && AnyTrue[rads, Function[R,
    With[{v0 = Quiet[N[R /. x -> r0, 40]], v = Quiet[N[(R /. x -> p0) - (R /. x -> r0), 40]]},
      NumericQ[v0] && NumericQ[v] && v0 != 0 && Abs[v] < 10^-tragerOption["FactoredLogandsDigits"] Abs[v0]]]]]]];

answerDigitsLost::usage = "answerDigitsLost[f, F, x] is the largest number of decimal digits the antiderivative F loses in machine arithmetic at the sample points of f (answerSamplePoints) where f is real: Log10 of |F(machine x0) - F(x0 to 30 digits)| over 2.2 10^-16 Max[1, |F(x0)|] (0 when they agree; 16 when the machine value is not a number). The measure of FactoredLogands.m's decision; deterministic (fixed rational points).";
answerDigitsLost[f_, F_, x_Symbol] := Module[{lost = 0, e30, em, fv},
  Do[
    fv = Quiet[N[f /. x -> p0, 20]];
    If[!NumericQ[fv] || Abs[Im[fv]] > 10^-15 Abs[fv], Continue[]];
    (* digits the radicals have lost already say nothing about the logands:
       1/(x (x^12 + 1)^(1/12)) was integrated a second time for them, 24 s
       for an answer that lost as many *)
    If[radicandSaturatedQ[f, x, p0], Continue[]];
    e30 = Quiet[N[F /. x -> p0, 30]];
    (* a complex value is compared as it is (a constant imaginary part is an
       admissible constant of integration) *)
    If[!NumericQ[e30], Continue[]];
    em = Quiet[N[F /. x -> N[p0]]];
    (* a value machine arithmetic cannot form (1/0 from a constant that
       cancels to zero) is every digit lost *)
    If[!NumericQ[em], lost = Max[lost, 16]; Continue[]];
    (* the real parts: where f is real an imaginary part of F is a constant
       of integration, and an ArcTanh of a real argument beyond 1 takes its
       +-I Pi/2 from the sign of a zero that machine and 30-digit evaluation
       need not share *)
    With[{err = Abs[Re[em] - Re[e30]]},
      If[err > 0, lost = Max[lost, N[Log10[err/(2.2 10^-16 Max[1, Abs[e30]])]]]]],
    {p0, answerSamplePoints[f, x]}];
  lost];

answerRealPoints::usage = "answerRealPoints[f, F, x] is the number of sample points of answerDigitsLost where f is real and F is real and defined (its 30-digit value has an imaginary part below 10^-20 of its size): factoredAlternative never takes an answer real at fewer of them.";
answerRealPoints[f_, F_, x_Symbol] := Count[answerSamplePoints[f, x], p0_ /; With[{fv = Quiet[N[f /. x -> p0, 20]]},
    NumericQ[fv] && Abs[Im[fv]] <= 10^-15 Abs[fv] &&
    With[{e30 = Quiet[N[F /. x -> p0, 30]]}, NumericQ[e30] && Abs[Im[e30]] < 10^-20 Max[1, Abs[e30]]]]];

factoredAlternative::usage = "factoredAlternative[f, x, method, r] is the answer r of TragerIntegrate; when r came from the orbit construction and loses more than tragerOption[\"FactoredLogandsDigits\"] digits in machine arithmetic (answerDigitsLost), r with its constants spelled stably (stableConstants) when that suffices, else (when an orbit class could be factored, tragerFactorableSeen) the answer of a second integration with factored orbit logands (tragerFactoredMode) when it loses at most that many digits, verifies, keeps a real form (no RootSum or complex constant where r had none), is real at as many sample points (answerRealPoints), jumps on the real line and at the ends of the real domain no more than r (Trager`RealJumps, RootSumPresent`EndpointJumps) and has its steps certified (StepCertificate). Off with tragerOption[\"FactoredLogands\"] -> False.";
factoredAlternative[f_, x_Symbol, method_String, r_] := Module[{lost, r2, lost2, ok},
  If[!TrueQ[tragerOption["FactoredLogands"]] || TrueQ[tragerFactoredMode] || tragerFailQ[r] || ListQ[r] ||
     !FreeQ[r, Integrate | $Failed | $Aborted | RootSum] || !MemberQ[logRoutes[], "Orbit"], Return[r, Module]];
  lost = answerDigitsLost[f, r, x];
  tragerVerbose[1, "conditioning of the answer in machine arithmetic (answerDigitsLost)", "digits lost" -> lost];
  If[lost <= tragerOption["FactoredLogandsDigits"], Return[r, Module]];
  (* the constants alone first (stableConstants): no second integration when
     they were the only cause *)
  With[{rs = stableConstants[r, x]},
    If[rs =!= r && answerDigitsLost[f, rs, x] <= tragerOption["FactoredLogandsDigits"] && TrueQ[antiderivativeQ[f, rs, x]] &&
       answerRealPoints[f, rs, x] >= answerRealPoints[f, r, x],
      tragerNoteRoute["StableConstants"]; Return[rs, Module]]];
  (* no orbit class that factoredOrbitGroup could change: no second integration *)
  If[!TrueQ[tragerFactorableSeen], Return[r, Module]];
  r2 = Block[{tragerFactoredMode = True,
      tragerFactoredLimit = Max[3000, tragerOption["FactoredLogandsGrowth"] LeafCount[r]]}, catchTrager[tragerIntegrateBody[f, x, method]]];
  If[tragerFailQ[r2] || ListQ[r2] || !FreeQ[r2, Integrate | $Failed | $Aborted], Return[r, Module]];
  r2 = stableConstants[r2, x];
  lost2 = answerDigitsLost[f, r2, x];
  (* a real form is not traded for RootSums or complex constants *)
  ok = lost2 <= tragerOption["FactoredLogandsDigits"] && (!FreeQ[r, RootSum | Complex] || FreeQ[r2, RootSum | Complex]) &&
    TrueQ[antiderivativeQ[f, r2, x]] &&
    answerRealPoints[f, r2, x] >= answerRealPoints[f, r, x] &&
    Length[Trager`RealJumps[f, r2, x]] <= Length[Trager`RealJumps[f, r, x]] &&
    Length[RootSumPresent`EndpointJumps[f, r2, x]] <= Length[RootSumPresent`EndpointJumps[f, r, x]] &&
    (FreeQ[r2, UnitStep] || TrueQ[RootSumPresent`StepCertificate[r2, x]]);
  tragerVerbose[1, "factored orbit logands (FactoredLogands.m)", "digits lost, single logand" -> lost,
    "digits lost, factored" -> lost2, "taken" -> ok];
  If[ok, tragerNoteRoute["FactoredLogands"]; r2, r]];

(* -------------------------------------------------------------------------- *)
(* Stable spelling of the constants.  The real form writes the roots of the   *)
(* residue polynomial by radicals; a small root comes out as a difference of  *)
(* large radicals (-249003 + 143762 Sqrt[3] = 0.088 on the example, every     *)
(* digit of it but ten lost in machine arithmetic, and a coefficient          *)
(* 369047375582 Sqrt[2] 3^(1/4) r - 213069601636 Sqrt[2] 3^(3/4) r computed   *)
(* to exactly 0 -- an ArcTanh of 1/0).  A constant sum of two terms that      *)
(* cancels, |t1 + t2| < 10^-4 (|t1| + |t2|), is written (t1^2 - t2^2)/(t1 - t2) *)
(* when the numerator does not cancel itself: the squares of radicals are     *)
(* exact, and the conjugate t1 - t2 adds.                                     *)
(* -------------------------------------------------------------------------- *)

stableConstants::usage = "stableConstants[F, x] is F with every constant (free of x, real) sum of two terms t1 + t2 that cancels, |t1 + t2| < 10^-4 (|t1| + |t2|), written (t1^2 - t2^2)/(t1 - t2), innermost first, when the expanded numerator t1^2 - t2^2 does not cancel in its turn: the same value, computed in machine arithmetic without the cancellation (see above). Used by factoredAlternative on badly conditioned answers only.";
stableConstants[F_, x_Symbol] := Module[{cancelQ, cands, rules = {}, c1, new},
  cancelQ[s_] := With[{v = Quiet[N[s, 30]], w = Quiet[N[Total[Abs[List @@ s]], 30]]},
    NumericQ[v] && NumericQ[w] && w > 0 && Abs[Im[v]] < 10^-25 w && Abs[v] < 10^-4 w];
  (* the distinct candidates, innermost (smallest) first; each written with
     the rewrites of the constants inside it before it is tested *)
  cands = SortBy[DeleteDuplicates[Cases[F, s_Plus /; Length[s] === 2 && FreeQ[s, x] && NumericQ[s] &&
      !FreeQ[s, Power[_, _Rational]], {0, Infinity}]], LeafCount];
  Do[
    c1 = c /. rules;
    new = If[Head[c1] === Plus && Length[c1] === 2 && cancelQ[c1],
      With[{num = Expand[c1[[1]]^2 - c1[[2]]^2]},
        If[Head[num] === Plus && cancelQ[num], c1, num/(c1[[1]] - c1[[2]])]],
      c1];
    If[new =!= c, AppendTo[rules, c -> new]],
    {c, cands}];
  If[rules === {}, F, F /. Dispatch[rules]]];

(* -------------------------------------------------------------------------- *)
(* The presentation of a factored answer.  The passes of presentable are the  *)
(* same, each kept only when it does not lose digits in machine arithmetic    *)
(* that its input kept (answerDigitsLost, once the form has no RootSum), with *)
(* its constants spelled stably (stableConstants): canonicalLogands writes a  *)
(* logand N/D as one element N D'/Norm(D), D' the conjugate cofactor over the *)
(* curve -- a removable 0/0 at a real pole where D vanishes, which undid the  *)
(* factorisation (an ArcTanh wrong by 1.5e-2 at x = -1.084 on the example).   *)
(* -------------------------------------------------------------------------- *)

factoredPresentable::usage = "factoredPresentable[f, F, x] is presentable0 for an answer with factored logands (tragerFactoredMode): the same passes in the same order, each result with its constants spelled stably (stableConstants) and kept only when it loses no more digits in machine arithmetic than its input, or the threshold tragerOption[\"FactoredLogandsDigits\"] (answerDigitsLost; a form with a RootSum is not measured).";
factoredPresentable[f_, Fx0_, x_Symbol] := Module[{passes, step},
  passes = {{"constFieldPresent", constFieldPresent[f, #, x] &}, {"tragerParamPresent", tragerParamPresent[f, #, x] &},
    {"presentReal", presentReal[f, #, x] &}, {"tragerParamPresent", tragerParamPresent[f, #, x] &},
    {"collectLogArgs", collectLogArgs[f, #, x] &}, {"presentLogs", presentLogs[f, #, x] &},
    {"canonicalLogands", canonicalLogands[#, f, x] &}, {"rootConstantsRadical", rootConstantsRadical[f, #, x] &},
    {"realLogands", realLogands[f, #, x] &}, {"complexStretchForm", complexStretchForm[f, #, x] &},
    {"tidyCoefficients", tidyCoefficients[f, #, x] &}, {"realArcTanhForm", realArcTanhForm[f, #, x] &},
    {"removableForm", removableForm[f, #, x] &}};
  (* the state is {G, digits lost by G (None while G has a RootSum or is not
     measured yet)}: each form is measured once *)
  step[{G_, l1_}, pass_] := Module[{G2 = pass[[2]][G], l0 = l1, l2},
    If[G2 === G, Return[{G, l1}, Module]];
    If[LeafCount[G2] > tragerFactoredLimit,
      Throw[tragerFail["Decline", "the factored answer is too large", <|"leaves" -> LeafCount[G2]|>], "TragerFail"]];
    G2 = stableConstants[G2, x];
    If[!FreeQ[G2, RootSum] || !FreeQ[G, RootSum],
      tragerVerbose[2, "factored presentation: " <> pass[[1]] <> " (factoredPresentable)", "leaves before -> after" -> {LeafCount[G], LeafCount[G2]},
        "RootSum" -> !FreeQ[G2, RootSum]];
      Return[{G2, None}, Module]];
    If[l0 === None, l0 = answerDigitsLost[f, G, x]];
    l2 = answerDigitsLost[f, G2, x];
    tragerVerbose[2, "factored presentation: " <> pass[[1]] <> " (factoredPresentable)", "digits lost before -> after" -> {l0, l2},
      "leaves before -> after" -> {LeafCount[G], LeafCount[G2]}];
    If[l2 > Max[l0, tragerOption["FactoredLogandsDigits"]], {G, l0}, {G2, l2}]];
  First[Fold[step, {Fx0, None}, passes]]];
