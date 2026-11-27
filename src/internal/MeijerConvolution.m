(* MeijerConvolution.m -- definite integrals over (0, Infinity) of
   C x^alpha K1(x) K2(x) by the Meijer G-function convolution theorem.

   Loaded lazily by the definite-integration stage "MeijerConvolution"
   (src/calculus/integrate.c).  All symbols are qualified in MeijerConvolution`.

   KERNELS.  Each kernel is written as  coef * G^{m,n}_{p,q}(w u | a; b)  in a
   common variable u = x^h.  With h = 2 every Bessel function is a G-function
   of x^2, and exp / cos / sin of x become G-functions of x^2 through the
   duplication formula:
     BesselJ[nu, b x] = G^{1,0}_{0,2}(b^2 u/4 | nu/2; -nu/2)
     BesselY[nu, b x] = G^{2,0}_{1,3}(b^2 u/4 | (-nu-1)/2; -nu/2, nu/2, (-nu-1)/2)
     BesselK[nu, b x] = 1/2 G^{2,0}_{0,2}(b^2 u/4 | nu/2, -nu/2)
     E^(-p x)         = Pi^(-1/2) G^{2,0}_{0,2}(p^2 u/4 | 0, 1/2)
     Cos[b x]         = Pi^(1/2) G^{1,0}_{0,2}(b^2 u/4 | 0; 1/2)
     Sin[b x]         = Pi^(1/2) G^{1,0}_{0,2}(b^2 u/4 | 1/2; 0)
     E^(-p x^2)       = G^{1,0}_{0,1}(p u | 0)
     BesselJ[nu, b x]^2 = Pi^(-1/2) G^{1,1}_{1,3}(b^2 u | 1/2; nu, -nu, 0)
     (a^2 + x^2)^-r   = a^(-2 r)/Gamma[r] G^{1,1}_{1,1}(u/a^2 | 1 - r; 0)
   (each verified numerically against Mathematica).

   THEOREM.  With u^(s-1) absorbed into the first factor
   (z^sigma G(z | a; b) = G(z | a + sigma; b + sigma)),
     INT_0^Inf G1(w1 u) G2(w2 u) du = (1/w1) G^{n+mu, m+nu}_{q+r, p+t}( w2/w1 |
         -b_1..-b_m, c_1..c_nu ; -b_{m+1}..-b_q, c_{nu+1}..c_r ||
         -a_1..-a_n, d_1..d_mu ; -a_{n+1}..-a_p, d_{mu+1}..d_t )
   (Prudnikov-Brychkov-Marichev 2.24.1.1).  The resulting MeijerG is reduced to
   named functions by Mathilda's MeijerG evaluator where it can be.

   VALIDITY.  Two separate questions.
   (1) Is each kernel identity valid at the given scale?  A G-function of
   b^2 u/4 is a function of b^2, so it equals the kernel only on the half-plane
   where (b^2)^(1/2) = b.  An odd kernel carries the phase there: with
   ph = b/Sqrt[b^2],
     BesselJ[nu, b x] = ph^nu G^{1,0}_{0,2}(...)     Sin[b x] = ph Pi^(1/2) G(...)
   for every b != 0 (J_nu(-x) = (-1)^nu J_nu(x), principal branch), while
   BesselY, BesselK and E^(-p x) have no such continuation (Y and K have a
   branch point, E^(-Sqrt[p^2] x) is not E^(-p x) for Re p < 0) and carry the
   side condition Re[b] > 0 (Re[p] > 0); Cos and the Gaussian are entire in
   b^2 and need nothing.
   (2) Does the integral converge?  That is the shared convergence
   certificate Integrate`ConvergenceCertificate (src/calculus/
   integrate_converge.c), which reads the local exponents at 0 and the
   exponential / oscillatory behaviour at Infinity of the whole integrand --
   including a complex scale, where a Bessel or trig kernel grows like
   E^(|Im b| x) -- under the kernels' side conditions.  A condition neither
   the certificate nor the assumptions decide is returned as a
   ConditionalExpression; a refuted one declines.  No numeric quadrature is
   used. *)

(* kernel -> {coef, {{an},{ap}}, {{bm},{bq}}, w, decay, freq, side}
   in u = x^2.  decay: "exp" | "osc" | "alg";  freq: oscillation frequency;
   side: the condition under which the identity holds (True if none). *)
MeijerConvolution`Kernel2[k_, x_] := Module[{nu, b, p, a, r},
  Which[
    MatchQ[k, BesselJ[_, _]] && FreeQ[k[[1]], x] && MeijerConvolution`LinQ[k[[2]], x],
      nu = k[[1]]; b = Coefficient[k[[2]], x, 1];
      {(b/Sqrt[b^2])^nu, {{}, {}}, {{nu/2}, {-nu/2}}, b^2/4, "osc", b, True},
    (* J_nu(z)^2 = Pi^(-1/2) G^{1,1}_{1,3}(z^2 | 1/2; nu, -nu, 0) (DLMF 10.8.3
       with mu = nu, by the duplication formula): one G kernel, so a square of
       J can meet a second kernel in the theorem. *)
    MatchQ[k, Power[BesselJ[_, _], 2]] && FreeQ[k[[1, 1]], x] &&
        MeijerConvolution`LinQ[k[[1, 2]], x],
      nu = k[[1, 1]]; b = Coefficient[k[[1, 2]], x, 1];
      {(b/Sqrt[b^2])^(2 nu) Pi^(-1/2), {{1/2}, {}}, {{nu}, {-nu, 0}}, b^2, "osc", 2 b, True},
    MatchQ[k, BesselY[_, _]] && FreeQ[k[[1]], x] && MeijerConvolution`LinQ[k[[2]], x],
      nu = k[[1]]; b = Coefficient[k[[2]], x, 1];
      {1, {{}, {(-nu - 1)/2}}, {{-nu/2, nu/2}, {(-nu - 1)/2}}, b^2/4, "osc", b, Re[b] > 0},
    MatchQ[k, BesselK[_, _]] && FreeQ[k[[1]], x] && MeijerConvolution`LinQ[k[[2]], x],
      nu = k[[1]]; b = Coefficient[k[[2]], x, 1];
      {1/2, {{}, {}}, {{nu/2, -nu/2}, {}}, b^2/4, "exp", b, Re[b] > 0},
    MatchQ[k, Power[E, _]] && MeijerConvolution`LinQ[k[[2]], x],
      p = -Coefficient[k[[2]], x, 1];
      {Pi^(-1/2), {{}, {}}, {{0, 1/2}, {}}, p^2/4, "exp", p, Re[p] > 0},
    MatchQ[k, Power[E, _]] && PolynomialQ[k[[2]], x] && Exponent[k[[2]], x] == 2 &&
        Coefficient[k[[2]], x, 1] === 0 && Coefficient[k[[2]], x, 0] === 0,
      p = -Coefficient[k[[2]], x, 2];
      {1, {{}, {}}, {{0}, {}}, p, "exp", p, True},
    MatchQ[k, Cos[_]] && MeijerConvolution`LinQ[k[[1]], x],
      b = Coefficient[k[[1]], x, 1];
      {Pi^(1/2), {{}, {}}, {{0}, {1/2}}, b^2/4, "osc", b, True},
    MatchQ[k, Sin[_]] && MeijerConvolution`LinQ[k[[1]], x],
      b = Coefficient[k[[1]], x, 1];
      {Pi^(1/2) b/Sqrt[b^2], {{}, {}}, {{1/2}, {0}}, b^2/4, "osc", b, True},
    MatchQ[k, Power[_, _]] && FreeQ[k[[2]], x] && PolynomialQ[k[[1]], x] &&
        Exponent[k[[1]], x] == 2 && Coefficient[k[[1]], x, 1] === 0 &&
        Coefficient[k[[1]], x, 2] === 1 && FreeQ[Coefficient[k[[1]], x, 0], x],
      a = Coefficient[k[[1]], x, 0]; r = -k[[2]];
      (* Re[a] > 0 keeps the zeros +-I Sqrt[a] off the real axis: with
         a = -b^2 the integrand has real poles and the theorem does not apply *)
      {a^(-r)/Gamma[r], {{1 - r}, {}}, {{0}, {}}, 1/a, "alg", 0, Re[a] > 0},
    True, $Failed]];

MeijerConvolution`LinQ[e_, x_] := PolynomialQ[e, x] && Exponent[e, x] == 1 && Coefficient[e, x, 0] === 0;

(* Split f = C x^alpha K1 K2 (exactly two x-dependent kernels). *)
(* The iterator g is a Module local: the package has no private context, so a
   bare g is the user's Global`g, and Do binds it dynamically -- with the
   integrand's own parameter named g (Log[a^2 + b^2 x^2]/(c^2 + g^2 x^2)^2,
   G&R 4.295.25) the factor being bound contained g and evaluation recursed
   to $RecursionLimit, which the cascade paid as a 40 s timeout. *)
MeijerConvolution`Split[f_, x_] := Module[{fs, C = 1, alpha = 0, ks = {}, g},
  fs = If[Head[f] === Times, List @@ f, {f}];
  Do[
    Which[
      FreeQ[g, x], C = C g,
      g === x, alpha += 1,
      MatchQ[g, Power[x, _]] && FreeQ[g[[2]], x], alpha += g[[2]],
      MatchQ[g, Power[E, _]] && Head[g[[2]]] === Plus,
        (* E^(-p x - q x^2) etc. arrive as one Power: split the exponent *)
        ks = Join[ks, (E^# &) /@ (List @@ g[[2]])],
      MatchQ[g, Power[_, n_Integer /; n >= 2]] &&
          MeijerConvolution`Kernel2[g, x] === $Failed &&
          MeijerConvolution`Kernel2[g[[1]], x] =!= $Failed,
        (* a power of a G kernel is a product of G kernels: BesselK[0, x]^2 *)
        ks = Join[ks, ConstantArray[g[[1]], g[[2]]]],
      True, AppendTo[ks, g]],
    {g, fs}];
  {C, alpha, ks}];

(* Prove a conjunction conjunct by conjunct, Refine first: Simplify leaves
   -b^2 > 0 under b > 0 as b^2 < 0 instead of refuting it. *)
MeijerConvolution`Prove[c_, assum_] := Module[{cs, r},
  cs = If[Head[c] === And, List @@ c, {c}];
  r = (With[{t = FixedPoint[Refine[#, assum] &, #, 4]}, If[BooleanQ[t], t, Simplify[t, assum]]] &) /@ cs;
  Which[MemberQ[r, False], False,
        AllTrue[r, TrueQ], True,
        True, And @@ DeleteCases[r, True]]];

MeijerConvolution`Run[f_, x_Symbol, assum_] := Catch[Module[
  {sp, C, alpha, ks, K1, K2, s, cside, cc, cond, res},
  sp = MeijerConvolution`Split[f, x];
  {C, alpha, ks} = sp;
  If[Length[ks] != 2, Throw[$Failed, MeijerConvolution`fail]];
  K1 = MeijerConvolution`Kernel2[ks[[1]], x];
  K2 = MeijerConvolution`Kernel2[ks[[2]], x];
  If[K1 === $Failed || K2 === $Failed, Throw[$Failed, MeijerConvolution`fail]];
  (* the identities' own validity conditions *)
  cside = K1[[7]] && K2[[7]];
  (* convergence: the shared certificate, under those conditions *)
  cc = Integrate`ConvergenceCertificate[f, {x, 0, Infinity},
         Assumptions -> assum, "SideConditions" -> cside];
  If[cc === False || cc === Undecided, Throw[$Failed, MeijerConvolution`fail]];
  cond = MeijerConvolution`Prove[cc && cside, assum];
  If[cond === False, Throw[$Failed, MeijerConvolution`fail]];
  (* u = x^2: x^alpha dx = u^((alpha+1)/2 - 1) du / 2 ;  s = (alpha+1)/2 *)
  s = (alpha + 1)/2;
  (* Two oscillating kernels of different frequency make the integral
     discontinuous where the frequencies cross (Weber-Schafheitlin), and the
     theorem's G holds only on the side where its argument w2/w1 is below 1.
     Build both orientations and choose by that side; the order of the factors
     in the product must not decide the answer.  Each arm is reduced under its
     own side (q < 1 or q > 1), which is what lets its G become a named
     function (ArcSin[b/a] for J0(a x) Sin(b x)/x). *)
  If[K1[[5]] === "osc" && K2[[5]] === "osc" && !TrueQ[Simplify[K1[[6]]^2 == K2[[6]]^2, assum]],
    Module[{q = K2[[4]]/K1[[4]], lt, gt, aq},
      lt = MeijerConvolution`Prove[q < 1, assum];
      gt = MeijerConvolution`Prove[q > 1, assum];
      aq[c_] := If[TrueQ[assum], c, assum && c];
      res = Which[
        lt === True, MeijerConvolution`Conv[K1, K2, C, s, assum],
        gt === True, MeijerConvolution`Conv[K2, K1, C, s, assum],
        True, With[{r12 = MeijerConvolution`Conv[K1, K2, C, s, aq[q < 1]],
                    r21 = MeijerConvolution`Conv[K2, K1, C, s, aq[q > 1]],
                    c12 = Simplify[q < 1, assum], c21 = Simplify[q > 1, assum]},
          MeijerConvolution`WithBoundary[
            DeleteCases[{{r12, c12}, {r21, c21}}, {_, False}], q, f, x, assum]]]],
    res = MeijerConvolution`Conv[K1, K2, C, s, assum]];
  If[cond === True, res, ConditionalExpression[res, cond]]],
  MeijerConvolution`fail];

(* The two orientations cover q < 1 and q > 1; the frequencies meet at q = 1,
   where the integrand is a different integral (equal frequencies: a
   non-oscillating part appears) and the theorem gives neither side's G.  A
   Piecewise without that point read 0 there -- Integrate[Sin[a x] Sin[b x]/x^2,
   {x, 0, Infinity}, Assumptions -> 0 < a <= b] was 0 at a = b, where it is
   a Pi/2 (G&R 3.741.3a, 3.828.2, 6.693.1-2).  So q == 1 is solved for one
   parameter, the boundary integrand integrated on its own, and its value is
   the Piecewise default (the only point the arms leave); when the boundary
   does not close, the point is excluded by ConditionalExpression instead. *)
MeijerConvolution`WithBoundary[arms_, q_, f_, x_, assum_] := Module[
  {vars, sols, sol, b0, as0},
  If[arms === {}, Throw[$Failed, MeijerConvolution`fail]];
  vars = Select[Variables[q], FreeQ[#, x] &];
  sols = Quiet[Solve[q == 1, vars]];
  (* a solution whose substituted assumptions are satisfiable: a = -b solves
     q == 1 too, but 0 < -b <= b has no point *)
  sol = If[ListQ[sols],
    SelectFirst[sols, (ListQ[#] && With[{a0 = Simplify[assum /. #]},
        a0 =!= False && (a0 === True ||
          With[{fi = Quiet[FindInstance[a0, Union[Cases[a0, sy_Symbol /; Context[sy] =!= "System`",
                                                          {0, Infinity}, Heads -> False]]]]},
            ListQ[fi] && fi =!= {}])]) &, None], None];
  If[sol =!= None,
    as0 = Simplify[assum /. sol];
    b0 = Quiet[Integrate[f /. sol, {x, 0, Infinity}, Assumptions -> as0]];
    If[FreeQ[b0, Integrate | Indeterminate | ComplexInfinity | DirectedInfinity] && FreeQ[b0, x],
      (* the boundary value, written in the original parameters *)
      Return[Piecewise[arms, Evaluate[b0]], Module]]];
  With[{pw = If[Length[arms] == 1, arms[[1, 1]], Piecewise[Evaluate[Most[arms]], Evaluate[arms[[-1, 1]]]]]},
    ConditionalExpression[pw, q != 1]]];

(* The convolution theorem with u^(s-1) absorbed into the first kernel. *)
MeijerConvolution`Conv[K1_, K2_, C_, s_, assum_] := Module[
  {w1 = K1[[4]], w2 = K2[[4]], an, ap, bm, bq, cn, cp, dm, dq},
  an = K1[[2, 1]] + s - 1; ap = K1[[2, 2]] + s - 1;
  bm = K1[[3, 1]] + s - 1; bq = K1[[3, 2]] + s - 1;
  cn = K2[[2, 1]]; cp = K2[[2, 2]]; dm = K2[[3, 1]]; dq = K2[[3, 2]];
  MeijerConvolution`Reduce[
    Simplify[(C/2) K1[[1]] K2[[1]] w1^(1 - s) (1/w1) MeijerG[{Join[-bm, cn], Join[-bq, cp]},
        {Join[-an, dm], Join[-ap, dq]}, w2/w1], assum], assum]];

(* A MeijerG the evaluator leaves standing is rewritten by FunctionExpand and
   refined under the assumptions in force -- for an arm of the two-orientation
   Piecewise that includes the arm's own side q < 1 or q > 1, which is what
   resolves FunctionExpand's region Piecewise (ArcSin[b/a] for J0(a x)
   Sin(b x)/x with b < a).  Kept only when it leaves no G, Piecewise or
   Indeterminate behind. *)
MeijerConvolution`Reduce[r_, assum_] := If[FreeQ[r, MeijerG], r,
  With[{fe = Quiet[Refine[FunctionExpand[r], assum]]},
    If[FreeQ[fe, MeijerG | Piecewise | Indeterminate | ComplexInfinity], Simplify[fe, assum], r]]];
