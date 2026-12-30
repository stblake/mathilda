(* RoachIntegrate.m -- definite integration by Meijer G functions:
   Integrate[f, {x, a, b}, Method -> "Roach"].

   Kelly Roach, "Meijer G Function Representations" (ISSAC '97) sec. 5 and
   "Solving Integrals with the Quantum Computer Algebra System" (2008). The
   integration theorems and their validity conditions are those of
   Prudnikov, Brychkov, Marichev, Integrals and Series vol. 3, sec. 2.24.1
   (the 35-case condition set, as tabulated at functions.wolfram.com
   07.34.21.0011 and implemented in SymPy's meijerint, BSD licence). The
   G -> named functions step is Roach's Formula algorithm
   (src/special_functions/hrep_core.c), reached through FunctionExpand.

   Loaded lazily by the definite stage METHOD_ROACH (src/calculus/integrate.c).
   Every symbol is qualified in Roach`.

   PIPELINE (Roach`Run):
     1. interval -> (0, Infinity): x -> x + a; (-Infinity, b) by x -> -x;
        the whole line split at 0; a finite [a, b] by x -> a + (b - a) x with
        the indicator Roach`Ind[x] = UnitStep[1 - x];
     2. linearity over the expanded integrand;
     3. each term C x^s F1(c1 x^q1) F2(c2 x^q2) with every factor a G function
        (Roach`GForm, the lookup table of PBM sec. 8.4): the Mellin transform
        of one G, or the convolution of two G (with argument inflation for a
        rational ratio of powers), under the validity conditions;
     4. fallbacks: t = E^-x for exponential integrands, t = Tan[x] for
        trigonometric ones on [0, Pi/2), integration by parts for an inverse
        function times a power;
     5. the resulting G -> FunctionExpand -> Refine under the assumptions.

   CONDITIONS. Each is decided under the call's assumptions: True drops it,
   False makes the term decline, anything else is kept and the answer is a
   ConditionalExpression. A result of a substitution route is checked by
   NIntegrate at a FindInstance point of the assumptions. *)

(* Every unqualified symbol below (pattern variables, locals) lives in
   Roach`Private`. In Global` a pattern variable a_ would be the user's own
   symbol a, and the integrand's parameters would be captured. *)
Roach`savedContextPath = $ContextPath;
$ContextPath = {"System`"};
Begin["Roach`Private`"];

(* ---------------------------------------------------------------- *)
(* Small helpers                                                    *)
(* ---------------------------------------------------------------- *)

(* {c, q} with e == c x^q, c free of x, q a nonzero rational; $Failed otherwise *)
Roach`CQ[e_, x_] := Module[{q, c},
  If[FreeQ[e, x], Return[$Failed]];
  q = Together[x D[e, x]/e];
  If[!FreeQ[q, x] || q === 0, Return[$Failed]];
  c = Together[e/x^q];
  If[!FreeQ[c, x], c = Simplify[PowerExpand[c]]];
  If[!FreeQ[c, x], $Failed, {c, q}]]

(* G term: Roach`g[C, {an, ap}, {bm, bq}, c, q] = C G^{m,n}_{p,q}(c x^q | a; b) *)
Roach`mk[C_, an_, ap_, bm_, bq_, arg_, x_] := With[{cq = Roach`CQ[arg, x]},
  If[cq === $Failed, $Failed, {Roach`g[C, {an, ap}, {bm, bq}, cq[[1]], cq[[2]]]}]]

(* Roach`Ind0[t] is inert and stands for UnitStep[1 - t] *)

(* True when t == x^q with q > 0: then UnitStep[1 - t] == UnitStep[1 - x] on
   x > 0, so a G-form carrying theta(1 - t) may stand for Roach`Ind0[x]. With
   a coefficient c != 1 it would be theta(1 - c x^q), a different interval. *)
Roach`unitQ[t_, x_] := With[{cq = Roach`CQ[t, x]},
  cq =!= $Failed && cq[[1]] === 1 && TrueQ[cq[[2]] > 0]]

(* ---------------------------------------------------------------- *)
(* Function -> G table (PBM vol. 3 sec. 8.4)                         *)
(* Returns a list of G terms whose sum is the factor, or $Failed.    *)
(* ---------------------------------------------------------------- *)

Roach`GForm[f_, x_] := Roach`GForm1[f, x]

Roach`GForm1[Power[E, t_], x_] := Roach`mk[1, {}, {}, {0}, {}, -t, x]
Roach`GForm1[Power[b_ + t_, ma_], x_] /; FreeQ[b, x] && FreeQ[ma, x] && !FreeQ[t, x] &&
    Roach`CQ[t, x] =!= $Failed && !MatchQ[ma, _Integer?Positive] :=
  With[{a = -ma}, Roach`mk[b^(-a)/Gamma[a], {1 - a}, {}, {0}, {}, t/b, x]]
(* (1 - t)^(a-1) on 0 < t < 1, with the interval indicator *)
Roach`GForm1[Power[1 - t_, am1_] Roach`Ind0[x_], x_] /; FreeQ[am1, x] && Roach`unitQ[t, x] :=
  With[{a = am1 + 1}, Roach`mk[Gamma[a], {}, {a}, {0}, {}, t, x]]
Roach`GForm1[Roach`Ind0[x_], x_] := Roach`mk[1, {}, {1}, {0}, {}, x, x]
Roach`GForm1[Power[Log[t_], n_Integer?Positive] Roach`Ind0[x_], x_] /; Roach`unitQ[t, x] :=
  Roach`mk[(-1)^n n!, {}, ConstantArray[1, n + 1], ConstantArray[0, n + 1], {}, t, x]
Roach`GForm1[Log[t_] Roach`Ind0[x_], x_] /; Roach`unitQ[t, x] :=
  Roach`mk[-1, {}, {1, 1}, {0, 0}, {}, t, x]
Roach`GForm1[Log[1 + t_], x_] /; Roach`CQ[t, x] =!= $Failed :=
  Roach`mk[1, {1, 1}, {}, {1}, {0}, t, x]
Roach`GForm1[Sin[t_], x_] := Roach`mk[Sqrt[Pi], {}, {}, {1/2}, {0}, t^2/4, x]
Roach`GForm1[Cos[t_], x_] := Roach`mk[Sqrt[Pi], {}, {}, {0}, {1/2}, t^2/4, x]
Roach`GForm1[Sinh[t_], x_] := Roach`mk[Pi^(3/2), {}, {1}, {1/2}, {1, 0}, t^2/4, x]
Roach`GForm1[Cosh[t_], x_] := Roach`mk[Pi^(3/2), {}, {1/2}, {0}, {1/2, 1/2}, t^2/4, x]
Roach`GForm1[ArcTan[t_], x_] := Roach`mk[1/2, {1/2, 1}, {}, {1/2}, {0}, t^2, x]
(* ArcCot(t) = ArcTan(1/t) for t > 0: the ArcTan G at 1/t^2, flipped *)
Roach`GForm1[ArcCot[t_], x_] := Roach`mk[1/2, {1/2}, {1}, {1/2, 0}, {}, t^2, x]
Roach`GForm1[ExpIntegralEi[mt_], x_] /; Roach`CQ[-mt, x] =!= $Failed &&
    TrueQ[Simplify[Roach`CQ[-mt, x][[1]] > 0]] :=
  Roach`mk[-1, {}, {1}, {0, 0}, {}, -mt, x]       (* Ei(-t) = -E1(t), t > 0 *)
Roach`GForm1[ExpIntegralE[a_, t_], x_] /; FreeQ[a, x] := Roach`mk[1, {}, {a}, {a - 1, 0}, {}, t, x]
Roach`GForm1[SinIntegral[t_], x_] := Roach`mk[Sqrt[Pi]/2, {1}, {}, {1/2}, {0, 0}, t^2/4, x]
Roach`GForm1[CosIntegral[t_], x_] := Roach`mk[-Sqrt[Pi]/2, {}, {1}, {0, 0}, {1/2}, t^2/4, x]
Roach`GForm1[Erf[t_], x_] := Roach`mk[1/Sqrt[Pi], {1}, {}, {1/2}, {0}, t^2, x]
Roach`GForm1[Erfc[t_], x_] := Roach`mk[1/Sqrt[Pi], {}, {1}, {0, 1/2}, {}, t^2, x]
(* the rotations of an entry: Erfi(t) = -I Erf(I t), Shi(t) = -I Si(I t),
   L_a(t) = -I E^(-I a Pi/2) H_a(I t) (DLMF 7.2.3, 6.2.15, 11.2.2). Each G is
   the entry's at (I t)^2 = -t^2, on the branch u = I t (Roach`kernelRoot takes
   the principal square root of the negative coefficient: I, I/2) *)
Roach`GForm1[Erfi[t_], x_] := Roach`mk[-I/Sqrt[Pi], {1}, {}, {1/2}, {0}, -t^2, x]
Roach`GForm1[SinhIntegral[t_], x_] := Roach`mk[-I Sqrt[Pi]/2, {1}, {}, {1/2}, {0, 0}, -t^2/4, x]
Roach`GForm1[StruveL[a_, t_], x_] /; FreeQ[a, x] :=
  Roach`mk[-I Exp[-I a Pi/2], {(a + 1)/2}, {}, {(a + 1)/2}, {-a/2, a/2}, -t^2/4, x]
Roach`GForm1[Gamma[a_, t_], x_] /; FreeQ[a, x] := Roach`mk[1, {}, {1}, {a, 0}, {}, t, x]
Roach`GForm1[FresnelS[t_], x_] := Roach`mk[1/2, {1}, {}, {3/4}, {0, 1/4}, Pi^2 t^4/16, x]
Roach`GForm1[FresnelC[t_], x_] := Roach`mk[1/2, {1}, {}, {1/4}, {0, 3/4}, Pi^2 t^4/16, x]
Roach`GForm1[BesselJ[a_, t_], x_] /; FreeQ[a, x] := Roach`mk[1, {}, {}, {a/2}, {-a/2}, t^2/4, x]
Roach`GForm1[BesselY[a_, t_], x_] /; FreeQ[a, x] :=
  Roach`mk[1, {}, {-(a + 1)/2}, {a/2, -a/2}, {-(a + 1)/2}, t^2/4, x]
(* I_a(t) = Pi G^{1,0}_{1,3}(t^2/4 | (1+a)/2; a/2, -a/2, (1+a)/2) at +t^2/4
   (the entry once read -t^2/4, which is not I_a: 0.881 for I_0(7/10) = 1.126) *)
Roach`GForm1[BesselI[a_, t_], x_] /; FreeQ[a, x] :=
  Roach`mk[Pi, {}, {(1 + a)/2}, {a/2}, {-a/2, (1 + a)/2}, t^2/4, x]
Roach`GForm1[BesselK[a_, t_], x_] /; FreeQ[a, x] := Roach`mk[1/2, {}, {}, {a/2, -a/2}, {}, t^2/4, x]
Roach`GForm1[StruveH[a_, t_], x_] /; FreeQ[a, x] :=
  Roach`mk[1, {(a + 1)/2}, {}, {(a + 1)/2}, {-a/2, a/2}, t^2/4, x]
Roach`GForm1[EllipticK[t_], x_] := Roach`mk[1/2, {1/2, 1/2}, {}, {0}, {0}, -t, x]
Roach`GForm1[EllipticE[t_], x_] := Roach`mk[-1/4, {1/2, 3/2}, {}, {0}, {0}, -t, x]
(* products of Bessel functions of one argument *)
Roach`GForm1[Power[BesselJ[a_, t_], 2], x_] /; FreeQ[a, x] :=
  Roach`mk[1/Sqrt[Pi], {1/2}, {}, {a}, {-a, 0}, t^2, x]
(* J_mu J_nu and K_mu K_nu of one argument (PBM 8.4.23). From the Mellin
   transforms in u = t^2 and Legendre's duplication formula:
     M[J_mu J_nu](w) = Gamma((mu+nu)/2 + w) Gamma(1/2 - w) Gamma(1 - w) / (Sqrt[Pi]
       Gamma(1 + (nu-mu)/2 - w) Gamma(1 + (mu+nu)/2 - w) Gamma(1 + (mu-nu)/2 - w)),
     M[K_mu K_nu](w) = Sqrt[Pi]/2 Prod Gamma(w +- mu/2 +- nu/2) / (Gamma(w) Gamma(w + 1/2)).
   Both checked to 20 digits at mu = 3/10, nu = 7/5, t = 13/10. *)
Roach`GForm1[BesselJ[mu_, t_] BesselJ[nu_, t_], x_] /; FreeQ[{mu, nu}, x] :=
  Roach`mk[1/Sqrt[Pi], {1/2, 0}, {}, {(mu + nu)/2}, {(mu - nu)/2, -(mu + nu)/2, (nu - mu)/2}, t^2, x]
Roach`GForm1[BesselK[mu_, t_] BesselK[nu_, t_], x_] /; FreeQ[{mu, nu}, x] :=
  Roach`mk[Sqrt[Pi]/2, {}, {0, 1/2}, {(mu + nu)/2, (mu - nu)/2, (nu - mu)/2, -(mu + nu)/2}, {}, t^2, x]
Roach`GForm1[Power[BesselK[a_, t_], 2], x_] /; FreeQ[a, x] :=
  Roach`mk[Sqrt[Pi]/2, {}, {0, 1/2}, {a, 0, 0, -a}, {}, t^2, x]
(* a G function of the variable is its own form *)
Roach`GForm1[MeijerG[{an_List, ap_List}, {bm_List, bq_List}, t_], x_] :=
  Roach`mk[1, an, ap, bm, bq, t, x]
(* generalized hypergeometric functions (eq. 17 of Adamchik-Marichev):
     pFq(a; b; t) = Prod Gamma(b)/Prod Gamma(a) G^{1,p}_{p,q+1}(-t | 1 - a; 0, 1 - b),
   p <= q + 1, for p = q + 1 the continuation off the cut t >= 1 (2F1 at -2
   checked); a nonpositive-integer a_j (a polynomial, a Gamma pole above)
   declines, as does a nonpositive-integer b_j (the function is undefined) *)
Roach`pfqG[A_List, B_List, t_, x_] /; Length[A] <= Length[B] + 1 &&
    FreeQ[{A, B}, x] && !MemberQ[Join[A, B], _Integer?NonPositive] :=
  Roach`mk[Times @@ (Gamma /@ B)/Times @@ (Gamma /@ A), 1 - A, {}, {0}, 1 - B, -t, x]
Roach`pfqG[___] := $Failed
Roach`GForm1[HypergeometricPFQ[A_List, B_List, t_], x_] := Roach`pfqG[A, B, t, x]
Roach`GForm1[Hypergeometric0F1[b_, t_], x_] := Roach`pfqG[{}, {b}, t, x]
Roach`GForm1[Hypergeometric1F1[a_, b_, t_], x_] := Roach`pfqG[{a}, {b}, t, x]
Roach`GForm1[Hypergeometric2F1[a_, b_, c_, t_], x_] := Roach`pfqG[{a, b}, {c}, t, x]
(* U(a, b, t) = G^{2,1}_{1,2}(t | 1 - a; 0, 1 - b)/(Gamma(a) Gamma(a - b + 1)) *)
Roach`GForm1[HypergeometricU[a_, b_, t_], x_] /; FreeQ[{a, b}, x] &&
    !MatchQ[a, _Integer?NonPositive] && !MatchQ[a - b + 1, _Integer?NonPositive] :=
  Roach`mk[1/(Gamma[a] Gamma[a - b + 1]), {1 - a}, {}, {0, 1 - b}, {}, t, x]
Roach`GForm1[f_, x_] := $Failed

(* ---------------------------------------------------------------- *)
(* The branch of a G form on the definite route                      *)
(* ---------------------------------------------------------------- *)

(* THEOREM. A table entry F(t) = C G(s c0^k y^(q k)/m) with t = c0 y^q is
   derived for t > 0. The G is a function of t^k (k = 2: Sin, Erf, J_a, ...;
   k = 4: Fresnel), evaluated on its principal branch, so it is F at the
   principal k-th root of t^k: F_G(t) = F(w) with w = (t^k)^(1/k) (s = 1),
   or w = -I Sqrt[-t^2] for an entry written at -t^2 (Erfi, Shi). w = t only
   when -Pi/k < Arg[c0] <= Pi/k: for c0 < 0 the G form of Sin[c0 y] is
   Sin[Abs[c0] y], which turned E^(-a x) Sin[b x] into Abs[b]/(a^2 + b^2).
   When F(t) = t^r E(t^k) with E single-valued (odd and power-type entries),
     F(t) = (t^r/w^r) F_G(t) = (c0^r/w0^r) F_G(t),   w0 = w at y = 1,
   on y > 0 (the y^(q r) factors cancel, the principal powers of c0 y split
   for y > 0), so the entry holds for every c0 with that constant factor.
   An entry with no such form (Erfc, Ci, Y_a, K_a, ...) holds only on the
   sector, which becomes a condition. A non-integer power (b + t)^(-a) =
   b^(-a) (1 + t/b)^(-a) holds when b > 0 or t > 0 (c > 0): its arguments
   then add without wrapping.
   Roach`branchInfo[F, x] -> {factor, condition}; {1, True} for an entry
   with no branch to fix (an even F, a G of t itself). *)
Roach`kRoot[c0_, k_, 1] := (c0^k)^(1/k)
Roach`kRoot[c0_, 2, -1] := -I Sqrt[-c0^2]
Roach`oddF[c0_, k_, s_, r_] := {c0^r/Roach`kRoot[c0, k, s]^r, True}
Roach`sectorF[c0_, k_] := {1, -Pi/k < Arg[c0] <= Pi/k}
Roach`c0Of[t_, x_] := With[{cq = Roach`CQ[t, x]}, If[cq === $Failed, $Failed, cq[[1]]]]
Roach`branchInfo[f_, x_] := Module[{c0, r},
  r = Replace[f, {
    (Sin | Sinh | ArcTan | ArcCot | Erf | SinIntegral)[t_] :> {t, 2, 1, 1},
    (Erfi | SinhIntegral)[t_] :> {t, 2, -1, 1},
    (BesselJ | BesselI)[a_, t_] :> {t, 2, 1, a},
    StruveH[a_, t_] :> {t, 2, 1, a + 1},
    Power[BesselJ[a_, t_], 2] :> {t, 2, 1, 2 a},
    BesselJ[mu_, t_] BesselJ[nu_, t_] :> {t, 2, 1, mu + nu},
    FresnelS[t_] :> {t, 4, 1, 3},
    FresnelC[t_] :> {t, 4, 1, 1},
    (Erfc | CosIntegral)[t_] :> {t, 2, 0, 0},
    (BesselY | BesselK | StruveL)[_, t_] :> {t, 2, 0, 0},
    BesselK[_, t_] BesselK[_, t_] | Power[BesselK[_, t_], 2] :> {t, 2, 0, 0},
    Power[b_ + t_, ma_] /; FreeQ[b, x] && !FreeQ[t, x] :>
      If[IntegerQ[ma], None, {t, b}],
    _ :> None}];
  Which[
    r === None, {1, True},
    Length[r] == 2,
      c0 = Roach`c0Of[r[[1]], x];
      If[c0 === $Failed, {1, True}, {1, r[[2]] > 0 || c0 > 0}],
    True,
      c0 = Roach`c0Of[r[[1]], x];
      Which[c0 === $Failed, {1, True},
            TrueQ[Refine[c0 > 0, Roach`$assum]], {1, True},
            r[[3]] == 0, Roach`sectorF[c0, r[[2]]],
            True, Roach`oddF[c0, r[[2]], r[[3]], r[[4]]]]]]

(* the G form of a factor on the definite (Mellin) route: the branch factor
   folded into the coefficient, the branch condition appended to
   Roach`$bc (reset per term by the caller) *)
Roach`$bc = {};
Roach`GFormD[f_, x_] := Module[{gs = Roach`GForm[f, x], bi},
  If[!ListQ[gs], Return[gs]];
  bi = Roach`branchInfo[f, x];
  If[bi[[2]] =!= True, AppendTo[Roach`$bc, bi[[2]]]];
  If[bi[[1]] === 1, gs, ReplacePart[#, 1 -> bi[[1]] #[[1]]] & /@ gs]]

(* ---------------------------------------------------------------- *)
(* G-function bookkeeping                                           *)
(* ---------------------------------------------------------------- *)

Roach`mnpq[Roach`g[_, {an_, ap_}, {bm_, bq_}, _, _]] :=
  {Length[bm], Length[an], Length[an] + Length[ap], Length[bm] + Length[bq]}
Roach`nu[Roach`g[_, {an_, ap_}, {bm_, bq_}, _, _]] := Total[Join[bm, bq]] - Total[Join[an, ap]]
Roach`delta[g_Roach`g] := With[{k = Roach`mnpq[g]}, k[[1]] + k[[2]] - (k[[3]] + k[[4]])/2]
Roach`shift[Roach`g[C_, {an_, ap_}, {bm_, bq_}, c_, q_], e_] :=
  Roach`g[C, {an + e, ap + e}, {bm + e, bq + e}, c, q]
(* G(1/z) -> G'(z) *)
Roach`flip[Roach`g[C_, {an_, ap_}, {bm_, bq_}, c_, q_]] :=
  Roach`g[C, {1 - bm, 1 - bq}, {1 - an, 1 - ap}, 1/c, -q]
(* G(z) = C' G'(z^n): Gauss multiplication (Luke p. 150 eq. 5) *)
Roach`inflate[g : Roach`g[C_, {an_, ap_}, {bm_, bq_}, c_, q_], n_Integer] := Module[{v, Cn, inf},
  v = (Length[an] + Length[ap]) - (Length[bm] + Length[bq]);
  Cn = n^(1 + Roach`nu[g] + v/2)/(2 Pi)^((n - 1) Roach`delta[g]);
  inf[l_] := Flatten[Table[(a + i)/n, {a, l}, {i, 0, n - 1}]];
  Roach`g[C Cn, {inf[an], inf[ap]}, {inf[bm], inf[bq]}, c^n n^(n v), q n]]

Roach`MG[Roach`g[C_, {an_, ap_}, {bm_, bq_}, c_, q_], z_] := C MeijerG[{an, ap}, {bm, bq}, z]

(* Mellin transform of G at w: Prod Gamma(b_j + w) Gamma(1 - a_j - w) / ... *)
Roach`mellin[Roach`g[_, {an_, ap_}, {bm_, bq_}, _, _], w_] :=
  Times @@ (Gamma[# + w] & /@ bm) Times @@ (Gamma[1 - # - w] & /@ an) /
   (Times @@ (Gamma[1 - # - w] & /@ bq) Times @@ (Gamma[# + w] & /@ ap))

(* ---------------------------------------------------------------- *)
(* Validity conditions                                              *)
(* ---------------------------------------------------------------- *)

Roach`argOf[c_] := Arg[c]

(* int_0^oo G(eta x) dx exists (PBM 2.24.2, Luke 5.6.1); helper -> only at oo *)
Roach`cond1[g0 : Roach`g[_, {an_, ap_}, {bm_, bq_}, eta_, 1], helper_ : False] := Module[
  {m, n, p, q, delta, nu, c3, c3s, c4, conds = {}, ae = Roach`argOf[eta], s, g = g0},
  {m, n, p, q} = Roach`mnpq[g];
  If[p > q, Return[Roach`cond1[Roach`g[1, {1 - bm, 1 - bq}, {1 - an, 1 - ap}, 1/eta, 1], helper]]];
  delta = Roach`delta[g]; nu = Roach`nu[g];
  c3 = And @@ Join[(-Re[#] < 1) & /@ bm, (1 < 1 - Re[#]) & /@ an];
  c3s = And[c3, And @@ ((-Re[#] < 1) & /@ bq), And @@ ((1 < 1 - Re[#]) & /@ ap)];
  c4 = (-Re[nu] + (q + 1 - p)/2 > q - p);
  With[{tmp = {delta > 0, Abs[ae] < delta Pi}, extra = If[helper, {}, {eta != 0, c3}]},
    AppendTo[conds, And @@ Join[{1 <= n, p < q, 1 <= m}, tmp, extra]];
    AppendTo[conds, And @@ Join[{1 <= p, 1 <= m, q == p + 1, !(n == 0 && m == p + 1)}, tmp, extra]];
    AppendTo[conds, And @@ Join[{1 <= p, q == p},
      Table[Abs[ae] != (delta - 2 k) Pi, {k, 0, Ceiling[delta/2]}], tmp, extra]]];
  AppendTo[conds, And @@ Join[{n == 0, p + 1 <= m, m <= q, Abs[ae] < delta Pi}, If[helper, {}, {c3}]]];
  AppendTo[conds, And @@ Join[{p < q, 1 <= m, delta > 0, Abs[ae] == delta Pi}, If[helper, {}, {c3, c4}]]];
  AppendTo[conds, And @@ Join[{p <= q - 2, delta == 0, Abs[ae] == 0}, If[helper, {}, {c3, c4}]]];
  s = Total[MapThread[#2 - #1 &, {Take[Join[an, ap], Min[p, q]], Take[Join[bm, bq], Min[p, q]]}]];
  AppendTo[conds, And @@ Join[{p == q, delta == 0, ae == 0, eta != 0}, If[helper, {}, {c3}], {Re[s] < 0}]];
  AppendTo[conds, And @@ Join[{delta > 0, Abs[ae] < delta Pi}, If[helper, {}, {c3}]]];
  Or @@ conds]

(* int_0^oo G1(sigma x) G2(omega x) dx: PBM 2.24.1.1, conditions 1-35 (k = l = 1) *)
Roach`cond2[g1 : Roach`g[_, {c1n_, c1p_}, {d1m_, d1q_}, sigma_, 1],
            g2 : Roach`g[_, {a2n_, a2p_}, {b2m_, b2q_}, omega_, 1]] := Module[
  {s, t, u, v, m, n, p, q, bstar, cstar, rho, mu, phi, eta, psi, theta,
   C1, C2, C3, C4, C5, C6, C7, C8, C9, C10, C11, C12, C13, C14, C15, conds = {},
   asig = Roach`argOf[sigma], aom = Roach`argOf[omega], zos, zso, z0, lc, r, mt1, mt2},
  {s, t, u, v} = Roach`mnpq[g1]; {m, n, p, q} = Roach`mnpq[g2];
  bstar = s + t - (u + v)/2; cstar = m + n - (p + q)/2;
  rho = Roach`nu[g1] + (u - v)/2 + 1; mu = Roach`nu[g2] + (p - q)/2 + 1;
  phi = q - p - (v - u); eta = 1 - (v - u) - mu - rho;
  psi = If[q == p, Indeterminate, (Pi (q - m - n) + Abs[aom])/(q - p)];
  theta = If[v == u, Indeterminate, (Pi (v - s - t) + Abs[asig])/(v - u)];
  C1 = And @@ Flatten[{Table[!(IntegerQ[i - j] && i - j > 0), {i, c1n}, {j, d1m}],
                       Table[!(IntegerQ[i - j] && i - j > 0), {i, a2n}, {j, b2m}]}];
  C2 = And @@ Flatten[Table[Re[1 + i + j] > 0, {i, d1m}, {j, b2m}]];
  C3 = And @@ Flatten[Table[Re[1 + i + j] < 2, {i, c1n}, {j, a2n}]];
  C4 = And @@ ((p - q) Re[#] - Re[mu] > -3/2 & /@ c1n);
  C5 = And @@ ((p - q) Re[1 + #] - Re[mu] > -3/2 & /@ d1m);
  C6 = And @@ ((u - v) Re[#] - Re[rho] > -3/2 & /@ a2n);
  C7 = And @@ ((u - v) Re[1 + #] - Re[rho] > -3/2 & /@ b2m);
  C8 = Abs[phi] + 2 Re[(rho - 1) (q - p) + (v - u) (q - p) + (mu - 1) (v - u)] > 0;
  C9 = Abs[phi] - 2 Re[(rho - 1) (q - p) + (v - u) (q - p) + (mu - 1) (v - u)] > 0;
  C10 = Abs[asig] < bstar Pi; C11 = Abs[asig] == bstar Pi;
  C12 = Abs[aom] < cstar Pi;  C13 = Abs[aom] == cstar Pi;
  z0 = Exp[-(bstar + cstar) Pi I]; zos = z0 omega/sigma; zso = z0 sigma/omega;
  C14 = Or[And[phi == 0, bstar - 1 + cstar <= 0,
               Or[And[zos != 1, Abs[Arg[1 - zos]] < Pi], And[Re[mu + rho + v - u] < 1, zos == 1]]],
           And[phi == 0, cstar - 1 + bstar <= 0,
               Or[And[zso != 1, Abs[Arg[1 - zso]] < Pi], And[Re[mu + rho + q - p] < 1, zso == 1]]]];
  lc = If[q == p || v == u, Indeterminate,
          (q - p) Abs[omega]^(1/(q - p)) Cos[psi] + (v - u) Abs[sigma]^(1/(v - u)) Cos[theta]];
  C15 = If[lc === Indeterminate, False, lc > 0];
  Roach`pos[e_] := TrueQ[e > 0];
  conds = {
   And[m n s t != 0, Roach`pos[bstar], Roach`pos[cstar], C1, C2, C3, C10, C12],
   And[u == v, bstar == 0, Roach`pos[cstar], sigma > 0, Re[rho] < 1, C1, C2, C3, C12],
   And[p == q, cstar == 0, Roach`pos[bstar], omega > 0, Re[mu] < 1, C1, C2, C3, C10],
   And[p == q, u == v, bstar == 0, cstar == 0, sigma > 0, omega > 0, Re[mu] < 1, Re[rho] < 1,
       sigma != omega, C1, C2, C3],
   And[p == q, u == v, bstar == 0, cstar == 0, sigma > 0, omega > 0, Re[mu + rho] < 1,
       omega != sigma, C1, C2, C3],
   And[p > q, Roach`pos[s], Roach`pos[bstar], cstar >= 0, C1, C2, C3, C5, C10, C13],
   And[p < q, Roach`pos[t], Roach`pos[bstar], cstar >= 0, C1, C2, C3, C4, C10, C13],
   And[u > v, Roach`pos[m], Roach`pos[cstar], bstar >= 0, C1, C2, C3, C7, C11, C12],
   And[u < v, Roach`pos[n], Roach`pos[cstar], bstar >= 0, C1, C2, C3, C6, C11, C12],
   And[p > q, u == v, bstar == 0, cstar >= 0, sigma > 0, Re[rho] < 1, C1, C2, C3, C5, C13],
   And[p < q, u == v, bstar == 0, cstar >= 0, sigma > 0, Re[rho] < 1, C1, C2, C3, C4, C13],
   And[p == q, u > v, bstar >= 0, cstar == 0, omega > 0, Re[mu] < 1, C1, C2, C3, C7, C11],
   And[p == q, u < v, bstar >= 0, cstar == 0, omega > 0, Re[mu] < 1, C1, C2, C3, C6, C11],
   And[p < q, u > v, bstar >= 0, cstar >= 0, C1, C2, C3, C4, C7, C11, C13],
   And[p > q, u < v, bstar >= 0, cstar >= 0, C1, C2, C3, C5, C6, C11, C13],
   And[p > q, u > v, bstar >= 0, cstar >= 0, C1, C2, C3, C5, C7, C8, C11, C13, C14],
   And[p < q, u < v, bstar >= 0, cstar >= 0, C1, C2, C3, C4, C6, C9, C11, C13, C14],
   And[t == 0, Roach`pos[s], Roach`pos[bstar], Roach`pos[phi], C1, C2, C10],
   And[s == 0, Roach`pos[t], Roach`pos[bstar], TrueQ[phi < 0], C1, C3, C10],
   And[n == 0, Roach`pos[m], Roach`pos[cstar], TrueQ[phi < 0], C1, C2, C12],
   And[m == 0, Roach`pos[n], Roach`pos[cstar], Roach`pos[phi], C1, C3, C12],
   And[s t == 0, Roach`pos[bstar], Roach`pos[cstar], C1, C2, C3, C10, C12],
   And[m n == 0, Roach`pos[bstar], Roach`pos[cstar], C1, C2, C3, C10, C12]};
  (* Luke 1969: G1 decays exponentially, the Mellin transform of G2 exists *)
  mt1 = Roach`cond1[Roach`g[1, {c1n, c1p}, {d1m, d1q}, sigma, 1], True];
  mt2 = Roach`cond1[Roach`g[1, {a2n, a2p}, {b2m, b2q}, omega, 1], True];
  conds = Join[conds, {
   And[mt2, t == 0, u < s, Roach`pos[bstar], C10, C1, C2, C3],
   And[mt2, s == 0, v < t, Roach`pos[bstar], C10, C1, C2, C3],
   And[mt1, n == 0, p < m, Roach`pos[cstar], C12, C1, C2, C3],
   And[mt1, m == 0, q < n, Roach`pos[cstar], C12, C1, C2, C3]}];
  r = Or @@ conds;
  If[r =!= False, Return[r]];
  conds = Join[conds, {
   And[m + n > p, t == 0, phi == 0, Roach`pos[s], Roach`pos[bstar], TrueQ[cstar < 0],
       Abs[aom] < (m + n - p + 1) Pi, C1, C2, C10, C14, C15],
   And[m + n > q, s == 0, phi == 0, Roach`pos[t], Roach`pos[bstar], TrueQ[cstar < 0],
       Abs[aom] < (m + n - q + 1) Pi, C1, C3, C10, C14, C15],
   And[p == q - 1, t == 0, phi == 0, Roach`pos[s], Roach`pos[bstar], cstar >= 0,
       cstar Pi < Abs[aom], C1, C2, C10, C14, C15],
   And[p == q + 1, s == 0, phi == 0, Roach`pos[t], Roach`pos[bstar], cstar >= 0,
       cstar Pi < Abs[aom], C1, C3, C10, C14, C15],
   And[p < q - 1, t == 0, phi == 0, Roach`pos[s], Roach`pos[bstar], cstar >= 0,
       cstar Pi < Abs[aom], Abs[aom] < (m + n - p + 1) Pi, C1, C2, C10, C14, C15],
   And[p > q + 1, s == 0, phi == 0, Roach`pos[t], Roach`pos[bstar], cstar >= 0,
       cstar Pi < Abs[aom], Abs[aom] < (m + n - q + 1) Pi, C1, C3, C10, C14, C15],
   And[n == 0, phi == 0, s + t > 0, Roach`pos[m], Roach`pos[cstar], TrueQ[bstar < 0],
       Abs[asig] < (s + t - u + 1) Pi, C1, C2, C12, C14, C15],
   And[m == 0, phi == 0, s + t > v, Roach`pos[n], Roach`pos[cstar], TrueQ[bstar < 0],
       Abs[asig] < (s + t - v + 1) Pi, C1, C3, C12, C14, C15],
   And[n == 0, phi == 0, u == v - 1, Roach`pos[m], Roach`pos[cstar], bstar >= 0,
       bstar Pi < Abs[asig], Abs[asig] < (bstar + 1) Pi, C1, C2, C12, C14, C15],
   And[m == 0, phi == 0, u == v + 1, Roach`pos[n], Roach`pos[cstar], bstar >= 0,
       bstar Pi < Abs[asig], Abs[asig] < (bstar + 1) Pi, C1, C3, C12, C14, C15],
   And[n == 0, phi == 0, u < v - 1, Roach`pos[m], Roach`pos[cstar], bstar >= 0,
       bstar Pi < Abs[asig], Abs[asig] < (s + t - u + 1) Pi, C1, C2, C12, C14, C15],
   And[m == 0, phi == 0, u > v + 1, Roach`pos[n], Roach`pos[cstar], bstar >= 0,
       bstar Pi < Abs[asig], Abs[asig] < (s + t - v + 1) Pi, C1, C3, C12, C14, C15]}];
  Or @@ conds]

(* decide a condition under the assumptions: True | False | residual.
   Each relational atom is refined on its own, which is fast and catches what
   the assumptions imply (b > 0 && b < c from c > b > 0). The And/Or/Not
   structure then folds by evaluation. *)
Roach`atom[r_, assum_] := Module[{v = Internal`CPUTimeConstrained[Refine[r, assum], 1, r]},
  If[v === True || v === False, v,
    With[{w = Internal`CPUTimeConstrained[Simplify[r, assum], 1, v]}, If[w === True || w === False, w, v]]]]
Roach`decide[c_, assum_] := Module[{r},
  r = c /. rel : (_Less | _Greater | _LessEqual | _GreaterEqual | _Equal | _Unequal) :>
            Roach`atom[rel, assum];
  If[r === True || r === False, r, Internal`CPUTimeConstrained[Simplify[r, assum], 2, r]]]

(* ---------------------------------------------------------------- *)
(* The two theorems                                                 *)
(* ---------------------------------------------------------------- *)

(* the sign of an exponent under the call's assumptions: 1, -1 or 0 (unknown) *)
Roach`$assum = True;
Roach`sgn[q_] := Which[TrueQ[Refine[q > 0, Roach`$assum]], 1,
                       TrueQ[Refine[q < 0, Roach`$assum]], -1, True, 0]

(* int_0^oo K x^s G(c x^q) dx  ->  {value, condition} *)
Roach`int1[K_, s_, g0 : Roach`g[C_, ap_, bp_, c_, q_], x_] := Module[{e, g, gs, sq = Roach`sgn[q]},
  (* t = x^q: int x^s G(c x^q) dx = (1/|q|) int t^((s+1)/q - 1) G(c t) dt *)
  If[sq == 0, Return[$Failed]];
  g = If[sq < 0, Roach`flip[g0], g0];
  e = (s + 1)/(sq q) - 1;
  gs = Roach`shift[Roach`g[1, g[[2]], g[[3]], g[[4]], 1], e];
  (* int_0^oo t^e G(c t) dt = c^(-e-1) M[G](e + 1) *)
  {K C/(sq q) g[[4]]^(-e - 1) Roach`mellin[Roach`g[1, g[[2]], g[[3]], 1, 1], e + 1],
   Roach`cond1[Roach`g[1, gs[[2]], gs[[3]], g[[4]], 1]]}]

(* int_0^oo K x^s G1(c1 x^q1) G2(c2 x^q2) dx -> {value, condition} (Saxena) *)
Roach`int2[K_, s_, g10_, g20_, x_] := Module[
  {g1 = g10, g2 = g20, q1, q2, tau, r1, r2, b, e, a1, a2, h1, h2, val, cond,
   sig, om, s1, t1, u1, v1, sect},
  If[g1[[5]] < 0, g1 = Roach`flip[g1]];
  If[g2[[5]] < 0, g2 = Roach`flip[g2]];
  q1 = g1[[5]]; q2 = g2[[5]];
  If[!MatchQ[q1, _Integer | _Rational] || !MatchQ[q2, _Integer | _Rational], Return[$Failed]];
  (* common power tau = lcm of numerators over gcd of denominators *)
  tau = LCM[Numerator[q1] Denominator[q2], Numerator[q2] Denominator[q1]];
  r1 = tau/(Numerator[q1] Denominator[q2]); r2 = tau/(Numerator[q2] Denominator[q1]);
  (* Gauss multiplication G(z) = C' G'(z^n) reads z^(-n s) as (z^n)^(-s), true
     on the principal branch only when -Pi/n < Arg[z] <= Pi/n; z = c x^q with
     x > 0, so this is a condition on Arg[c]. Without it 1/(x - a) at
     Im[a] != 0, inflated against 1/(1 + x^2), gave a wrong G of a^2. The
     edge Arg[c] = Pi/n puts z^n on the cut of G', where the convolution's
     G(omega/sigma) took the other side (the conjugate value at a = 3 I/4), so
     the sector is open. *)
  sect = And[If[r1 != 1, Abs[Arg[g1[[4]]]] < Pi/r1, True],
             If[r2 != 1, Abs[Arg[g2[[4]]]] < Pi/r2, True]];
  If[r1 != 1, g1 = Roach`inflate[g1, r1]];
  If[r2 != 1, g2 = Roach`inflate[g2, r2]];
  b = g1[[5]];                       (* == g2[[5]] *)
  (* t = x^b, absorb t^e into g1 *)
  e = (s + 1)/b - 1;
  a1 = g1[[4]]; a2 = g2[[4]];
  h1 = Roach`g[1, g1[[2]] + e, g1[[3]] + e, a1, 1];
  h2 = Roach`g[1, g2[[2]], g2[[3]], a2, 1];
  (* int_0^oo G1(a1 t) G2(a2 t) dt = (1/a1) G(a2/a1 | ...) (Luke 5.6.2 eq. 1) *)
  val = K g1[[1]] g2[[1]]/(Abs[b] a1^e) / a1 *
    MeijerG[{Join[-h1[[3, 1]], h2[[2, 1]]], Join[h2[[2, 2]], -h1[[3, 2]]]},
            {Join[-h1[[2, 1]], h2[[3, 1]]], Join[h2[[3, 2]], -h1[[2, 2]]]}, a2/a1];
  cond = Roach`cond2[h1, h2] && sect;
  {val, cond}]

(* A growing exponential E^(w x^q), w > 0: its G, G^{1,0}_{0,1}(-w x^q), has
   arg pi, outside every PBM 2.24.1 sector, yet the product converges when
   the other factor decays exponentially faster (Ei(-x^2) ~ -E^(-x^2)/x^2
   against E^(a^2 x^2), a^2 < 1).

   The value is the analytic continuation of the decaying case. Write c for
   the exponential's G argument. L(c) = int x^s G1(sigma x^q1) E^(-c x^q) dx
   is analytic in c on the region where it converges, which contains the arc
   c = w E^(I theta), 0 <= theta <= pi. At theta = 0, the PBM conditions hold
   and L(c) is the Saxena G of c/sigma. That G is analytic in the open upper
   half plane, and its principal value at arg pi is the limit from above. So
   L(-w) is the same formula at c = -w, with c/sigma at arg pi. The
   exponential must be the second factor, so that the argument is c/sigma
   and not sigma/c, which would be at arg -pi. It must also not be inflated,
   since (-w)^n loses the arg.

   Convergence at infinity: G1 = G^{q1,0}_{p1,q1}(sigma y), p1 < q1, with
   y = x^beta1, behaves as y^theta E^(-(q1 - p1) (sigma y)^(1/(q1 - p1)))
   (Luke 5.7 Theorem 5), i.e. E^(-D x^k) with k = beta1/(q1 - p1) and
   D = (q1 - p1) sigma^(1/(q1 - p1)). The product converges for k > q, or
   for k == q and w < D. On k == q, w == D the power decides; that case
   declines. *)
Roach`growQ[Roach`g[_, {{}, {}}, {{_}, {}}, c_, q_]] :=
  TrueQ[Refine[c < 0, Roach`$assum]] && Roach`sgn[q] == 1
Roach`growQ[_] := False
Roach`int2grow[K_, s_, g1_, ge : Roach`g[Ce_, ae_, be_, c_, q_], x_] := Module[
  {m, n, p, qq, k, D, ok, rd, rv, q1 = g1[[5]], sigma = g1[[4]]},
  {m, n, p, qq} = Roach`mnpq[g1];
  If[!(n == 0 && m == qq && p < qq && Roach`sgn[q1] == 1), Return[$Failed]];
  If[!MatchQ[q1, _Integer | _Rational] || !MatchQ[q, _Integer | _Rational], Return[$Failed]];
  (* the exponential is not inflated: q divides into the common power *)
  If[LCM[Numerator[q1] Denominator[q], Numerator[q] Denominator[q1]] =!= Numerator[q] Denominator[q1],
    Return[$Failed]];
  k = q1/(qq - p); D = (qq - p) sigma^(1/(qq - p));
  ok = Which[k > q, True, k == q, -c < D, True, False];
  (* conditions of the decaying case, c -> -c = w > 0 *)
  rd = Roach`int2[K, s, g1, Roach`g[Ce, ae, be, -c, q], x];
  rv = Roach`int2[K, s, g1, ge, x];
  If[rd === $Failed || rv === $Failed, Return[$Failed]];
  {rv[[1]], ok && rd[[2]]}]

(* ---------------------------------------------------------------- *)
(* One term: C x^s F1 F2                                            *)
(* ---------------------------------------------------------------- *)

(* (k0 + k1 x^q)^e -> k0^e (1 + (k1/k0) x^q)^e when k0 > 0 under the
   assumptions, so that the table's (1 + t)^-a and (1 - t)^(a-1) forms match. *)
Roach`normBinom[Power[B_Plus, e_], x_] /; FreeQ[e, x] && Length[B] == 2 && !FreeQ[B, x] :=
  Module[{k0 = Select[B, FreeQ[#, x] &], k1, cq},
    k1 = B - k0;
    Which[
      k0 === 0 || TrueQ[k0 == 1], Power[B, e],
      TrueQ[Refine[k0 > 0, Roach`$assum]], Roach`pw[k0, e] Power[Expand[1 + k1/k0], e],
      (* (k1 x^q + k0)^e = k1^e x^(q e) (1 + (k0/k1) x^-q)^e for k1 > 0, x > 0 *)
      (cq = Roach`CQ[k1, x]) =!= $Failed && TrueQ[Refine[cq[[1]] > 0, Roach`$assum]],
        Roach`pw[cq[[1]], e] Roach`pw[x, cq[[2]] e] Power[Expand[1 + k0/k1], e],
      True, Power[B, e]]]
Roach`normBinom[e_, x_] := e

(* split a product into constant, power of x, and the other factors *)
Roach`split[f0_, x_] := Module[{f, fs, C = 1, s = 0, rest = {}},
  (* an integer power of a sum with negative powers of x: one fraction first,
     exact for an integer exponent (1/(1/t - t) = t/(1 - t^2)) *)
  f = f0 /. Power[B_Plus, e_Integer] /; !FreeQ[B, Power[x, _?Negative]] :> Together[B]^e;
  (* (x^a)^b = x^(a b) on x > 0, where every G form here lives: a MeijerG
     of x^(3/2) evaluates to a function of x^(3/2) with a (x^(3/2))^(1/3) *)
  f = f //. Power[Power[x, a_], b_] /; FreeQ[{a, b}, x] :> x^(a b);
  f = f /. pw : Power[_Plus, _] :> Roach`normBinom[pw, x];
  f = Expand[f /. Roach`pw -> Power, x];
  fs = If[Head[f] === Times, List @@ f, {f}];
  Do[Which[
      FreeQ[fi, x], C = C fi,
      fi === x, s = s + 1,
      MatchQ[fi, Power[x, _]] && FreeQ[fi[[2]], x], s = s + fi[[2]],
      MatchQ[fi, Power[E, _]], rest = Append[rest, fi],
      True, rest = Append[rest, fi]], {fi, fs}];
  (* E^(a + b) -> E^a E^b; several exponentials -> one *)
  {C, s, rest}]

(* the indicator joins a (1 - t)^a or Log factor, or stands alone *)
Roach`indQ[f_, x_] := MatchQ[f, Power[1 - _, _] | Power[Log[_], _] | Log[_] | Power[1 + _, _]]
Roach`attachInd[rest_, x_] := Module[{r = rest, i, all},
  If[FreeQ[r, Roach`Ind0], Return[{r}]];
  r = DeleteCases[r, Roach`Ind0[x]];
  (* theta^2 = theta: every factor that has an indicator form may carry it *)
  all = If[Count[r, _?(Roach`indQ[#, x] &)] >= 2,
          {If[Roach`indQ[#, x], # Roach`Ind0[x], #] & /@ r}, {}];
  Join[all, Table[If[i == 0, Append[r, Roach`Ind0[x]],
     ReplacePart[r, i -> r[[i]] Roach`Ind0[x]]], {i, 0, Length[r]}]]]

(* Log[x]^k x^s = d^k/ds^k x^s: a power of the log of the variable is
   removed from the term, the term is solved with x^(s + eps), and the result
   is differentiated k times in eps at 0. The validity conditions are open in
   s, so they hold at eps = 0 when they hold in a neighbourhood. This keeps a
   second indicator G off the integrand. A second indicator jumping at the
   same point (sigma = omega) is a case the PBM conditions exclude. *)
Roach`logPower[f_, x_] := Module[{fs = If[Head[f] === Times, List @@ f, {f}], k = 0, rest = {}},
  Do[Which[
      fi === Log[x], k += 1,
      MatchQ[fi, Power[Log[x], _Integer?Positive]], k += fi[[2]],
      True, AppendTo[rest, fi]], {fi, fs}];
  {k, Times @@ rest}]

(* On (0, 1): t^a (-Log t)^k / (1 - s t^m), s = +1 or -1, is a Lerch sum,
     int_0^1 t^a (-Log t)^k t^(m j) dt = k!/(a + 1 + m j)^(k+1),
   so the term is k! m^(-k-1) Phi(s, k+1, (a+1)/m): Zeta[k+1, (a+1)/m] for
   s = 1, and the alternating sum
   2^(-k-1) (Zeta[k+1, (a+1)/(2m)] - Zeta[k+1, (a+1+m)/(2m)]) for s = -1.
   Here 1/(1 - t^m) alone is not integrable at 1, so this is not two G
   functions. *)
Roach`lerchTerm[f_, x_, assum_] := Module[{C, s, rest, k = 0, m, sg, r = {}, a, h},
  If[FreeQ[f, Roach`Ind0[x]], Return[$Failed]];
  {C, s, rest} = Roach`split[f /. Roach`Ind0[x] -> 1, x];
  Do[Which[
      fi === Log[x], k += 1,
      MatchQ[fi, Power[Log[x], _Integer?Positive]], k += fi[[2]],
      MatchQ[fi, Power[1 + c_. Power[x, mm_.], -1] /; MatchQ[c, 1 | -1] && IntegerQ[mm] && mm > 0],
        AppendTo[r, fi],
      True, Return[$Failed, Module]], {fi, rest}];
  If[k < 1 || Length[r] != 1, Return[$Failed]];
  h = r[[1, 1]];                                   (* 1 + c x^m *)
  m = Exponent[h, x]; sg = -Coefficient[h, x, m];
  a = s;
  (* (-Log t)^k = (-1)^k Log[t]^k *)
  {C (-1)^k k! m^(-k - 1) If[sg === 1, Zeta[k + 1, (a + 1)/m],
     2^(-k - 1) (Zeta[k + 1, (a + 1)/(2 m)] - Zeta[k + 1, (a + 1 + m)/(2 m)])],
   Re[a] > -1}]

Roach`term[f_, x_, assum_] := Module[{k, g, r, v},
  r = Roach`term0[f, x, assum];
  If[r =!= $Failed, Return[r]];
  r = Roach`lerchTerm[f, x, assum];
  If[r =!= $Failed, Return[{r[[1]], Roach`decide[r[[2]], assum]}]];
  {k, g} = Roach`logPower[f, x];
  If[k == 0, Return[$Failed]];
  r = Roach`term0[g x^Roach`eps, x, assum];
  If[r === $Failed, Return[$Failed]];
  (* a derivative in a parameter of a pFq / MeijerG is not a closed form *)
  If[!FreeQ[r[[1]], HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1 | MeijerG],
    Return[$Failed]];
  v = Quiet[D[r[[1]], {Roach`eps, k}] /. Roach`eps -> 0];
  (* a Gamma pole cancelling at eps = 0 (PV: Pi Cot[Pi (1 + eps)/2] as a
     Gamma ratio): reduce the ratio to trigonometric form first *)
  If[!FreeQ[v, Indeterminate | ComplexInfinity],
    v = Quiet[D[Internal`CPUTimeConstrained[Simplify[FunctionExpand[r[[1]]]], 5, r[[1]]], {Roach`eps, k}] /.
              Roach`eps -> 0]];
  If[!FreeQ[v, Derivative | Indeterminate | ComplexInfinity], Return[$Failed]];
  {v, r[[2]] /. Roach`eps -> 0}]

(* ---------------------------------------------------------------- *)
(* Cauchy principal value (Roach ISSAC '97 sec. 5, PBM 2.24.1 under  *)
(* the Hilbert-kernel G)                                             *)
(* ---------------------------------------------------------------- *)

(* THEOREM. For 0 < Re w < 1,
     PV int_0^oo x^(w-1)/(1 - x) dx = Pi Cot[Pi w]
       = Pi Gamma[w] Gamma[1 - w]/(Gamma[1/2 + w] Gamma[1/2 - w]),
   which is the Mellin transform of Pi G^{1,1}_{2,2}(x | 0, 1/2; 0, 1/2).
   So under PV the kernel 1/(1 - x) IS that G function (a distribution: its
   p = q, delta = 0 and mu = 1 put it on the boundary of the PBM conditions,
   which is the pole). By Mellin-Parseval,
     PV int_0^oo f(x)/(1 - x) dx = (1/(2 Pi i)) int_L F(w) Pi Cot[Pi (1 - w)] dw
   on a line in the common strip, which is the one- or two-G theorem with the
   kernel G in place of an ordinary G. The theorem holds when
     (a) int_0^oo f(x)/(1 + x) dx converges (the same behaviour at 0 and oo,
         which gives the common strip), and
     (b) f is analytic at the pole x0.
   A kernel 1/(1 + t) with t = c x^q, c < 0 is the same G at -t = |c| x^q (pole
   at x0 = |c|^(-1/q)); PV is invariant under the smooth monotone change
   t = |c| x^q, so the scale and the power need nothing more. Condition (a) is
   decided by the PBM conditions with the kernel replaced by the ordinary
   1/(1 + |c| x^q) = G^{1,1}_{1,1}(|c| x^q | 0; 0); condition (b) holds unless
   the other G has p = q and its own singular point (-1)^(p-m-n) at x0. *)

Roach`$pv = False;

(* a factor 1/(1 + c x^q) with c < 0 under the assumptions:
   {PV kernel G, ordinary G for the conditions, the pole} *)
Roach`pvKernel[Power[B_Plus, -1], x_] /; Length[B] == 2 && MemberQ[List @@ B, 1] :=
  Module[{t = B - 1, cq},
    cq = Roach`CQ[t, x];
    If[cq === $Failed || !TrueQ[Refine[cq[[1]] < 0, Roach`$assum]], Return[$Failed]];
    {Roach`g[Pi, {{0}, {1/2}}, {{0}, {1/2}}, -cq[[1]], cq[[2]]],
     Roach`g[1, {{0}, {}}, {{0}, {}}, -cq[[1]], cq[[2]]],
     (-cq[[1]])^(-1/cq[[2]])}]
Roach`pvKernel[_, _] := $Failed

(* condition (b): the non-kernel G is analytic at the pole x0 *)
Roach`pvSmooth[g : Roach`g[_, {an_, ap_}, {bm_, bq_}, c_, q_], x0_] := Module[{m, n, p, qq},
  {m, n, p, qq} = Roach`mnpq[g];
  If[p != qq, True, c x0^q != (-1)^(p - m - n)]]

(* one PV term: grp has exactly one kernel factor -> {value, condition} or $Failed *)
Roach`pvTerm[C_, s_, grp_, x_] := Module[{ks, kpos, k, other, gs, rv, rc},
  ks = Roach`pvKernel[#, x] & /@ grp;
  kpos = Flatten[Position[ks, _List, {1}, Heads -> False]];
  If[Length[kpos] != 1, Return[$Failed]];
  k = ks[[kpos[[1]]]];
  Roach`$bc = {};
  other = Roach`GFormD[#, x] & /@ Delete[grp, kpos[[1]]];
  If[MemberQ[other, $Failed] || !And @@ (Length[#] == 1 & /@ other), Return[$Failed]];
  other = First /@ other;
  Switch[Length[other],
    0, rv = Roach`int1[C, s, k[[1]], x]; rc = Roach`int1[C, s, k[[2]], x],
    1, rv = Roach`int2[C, s, other[[1]], k[[1]], x]; rc = Roach`int2[C, s, other[[1]], k[[2]], x],
    _, Return[$Failed]];
  If[rv === $Failed || rc === $Failed, Return[$Failed]];
  {rv[[1]], And[rc[[2]], And @@ Roach`$bc, And @@ (Roach`pvSmooth[#, k[[3]]] & /@ other)]}]

(* the non-power factors of a term, with its exponentials merged and an
   exponential of a sum of x-powers split into one factor per power *)
Roach`prepRest[rest0_List, x_] := Module[{rest = rest0},
  With[{ex = Cases[rest, Power[E, _]]},
    If[Length[ex] > 1, rest = Append[DeleteCases[rest, Power[E, _]], E^Total[ex[[All, 2]]]]]];
  rest = Flatten[rest /. Power[E, p_Plus] /; !FreeQ[p, x] :> (E^# & /@ List @@ p)];
  Flatten[{rest}]]

(* while a term has more than k factors, fuse two whose product has a
   single-G entry of its own (J_mu J_nu, K_mu K_nu of one argument), so that
   e.g. E^-x J_mu(x) J_nu(x) is two G functions, not three *)
Roach`mergePairs[rest0_List, x_, k_] := Module[{rest = rest0, n, hit = True, i, j, g},
  While[hit && (n = Length[rest]) > k,
    hit = False;
    (* an indicator factor is attachInd's to place, never merged here *)
    Do[If[!hit && FreeQ[{rest[[i]], rest[[j]]}, Roach`Ind0],
         g = Quiet[Roach`GForm1[rest[[i]] rest[[j]], x]];
         If[MatchQ[g, {_}],
           rest = Append[Delete[rest, {{i}, {j}}], rest[[i]] rest[[j]]]; hit = True]],
       {i, 1, n - 1}, {j, i + 1, n}]];
  rest]

Roach`term0[f_, x_, assum_] := Module[{C, s, rest, groups, gs, res = $Failed, r, val, cond, out, bc},
  Roach`$assum = assum;
  {C, s, rest} = Roach`split[f, x];
  rest = Roach`prepRest[rest, x];
  (* the square of a factor with a G form and no single-G entry of its own
     (BesselK[a, t]^2, Erfc[t]^2, ...) is the product of two G functions,
     which the two-G theorem integrates *)
  rest = Flatten[rest /. Power[h_, 2] /; !MatchQ[h, _Plus | E] &&
      !ListQ[Quiet[Roach`GForm1[h^2, x]]] && ListQ[Quiet[Roach`GForm1[h, x]]] :> {h, h}];
  rest = Roach`mergePairs[rest, x, 2];
  Catch[
   Do[
     (* under PV, a group with a pole kernel goes to the PV theorem *)
     If[Roach`$pv && MemberQ[grp, Power[_Plus, -1]],
       r = Roach`pvTerm[C, s, grp, x];
       If[r =!= $Failed,
         {val, cond} = r;
         cond = Roach`decide[cond, assum];
         If[cond =!= False, Throw[{val, cond}]]]];
     Roach`$bc = {};
     gs = Roach`GFormD[#, x] & /@ grp;
     If[MemberQ[gs, $Failed], Continue[]];
     If[!And @@ (Length[#] == 1 & /@ gs), Continue[]];
     gs = First /@ gs;
     bc = And @@ Roach`$bc;
     Switch[Length[gs],
      0, Continue[],
      1, r = Roach`int1[C, s, gs[[1]], x],
      2, r = Which[
             Roach`growQ[gs[[2]]], Roach`int2grow[C, s, gs[[1]], gs[[2]], x],
             Roach`growQ[gs[[1]]], Roach`int2grow[C, s, gs[[2]], gs[[1]], x],
             True, Roach`int2[C, s, gs[[1]], gs[[2]], x]],
      _, Continue[]];
     If[r === $Failed, Continue[]];
     {val, cond} = r;
     cond = Roach`decide[cond && bc, assum];
     If[cond === False, Continue[]];
     Throw[{val, cond}],
     {grp, Roach`attachInd[rest, x]}];
   $Failed]]

(* ---------------------------------------------------------------- *)
(* (0, oo) driver with linearity and fallbacks                      *)
(* ---------------------------------------------------------------- *)

Roach`expandForms[f_, x_] := DeleteDuplicates[{f, Expand[f],
   Expand[TrigExpand[f]], Expand[f /. {Csch[u_] :> 2/(E^u - E^-u), Sech[u_] :> 2/(E^u + E^-u)}]}]

Roach`int0oo[f_, x_, assum_] := Module[{terms, res, val, cond = True, out = $Failed},
  Catch[
   Do[
     terms = If[Head[g] === Plus, List @@ g, {g}];
     res = Roach`term[#, x, assum] & /@ terms;
     If[MemberQ[res, $Failed], Continue[]];
     val = Total[res[[All, 1]]];
     cond = Roach`decide[And @@ res[[All, 2]], assum];
     If[cond === False, Continue[]];
     Throw[{val, cond}],
     {g, Roach`expandForms[f, x]}];
   $Failed]]

(* t = E^-x on (0, oo): int f(x) dx = int_0^1 f(-Log t) dt/t *)
Roach`expSubst[f_, x_, assum_] := Module[{t, g, r},
  If[FreeQ[f, Power[E, _?(!FreeQ[#, x] &)]] && FreeQ[f, Csch | Sech | Sinh | Cosh | Tanh | Coth], Return[$Failed]];
  g = f /. {Csch[u_] :> 2/(E^u - E^-u), Sech[u_] :> 2/(E^u + E^-u),
            Sinh[u_] :> (E^u - E^-u)/2, Cosh[u_] :> (E^u + E^-u)/2};
  (* E^(c x) becomes t^-c on evaluation. No PowerExpand: it is not valid
     on every branch, and Roach`normBinom does the rewriting that is valid
     for 0 < t < 1. *)
  g = (g /. x -> -Log[t])/t;
  If[!FreeQ[g /. Log[t] -> Roach`L, Log] || !FreeQ[g, Power[E, _]], Return[$Failed]];
  r = Roach`int0oo[Expand[g] Roach`Ind0[t], t, And[assum, 0 < t < 1]];
  r]

(* t = Tan[x] on [0, b], b <= Pi/2 *)
Roach`tanSubst[f_, x_, b_, assum_] := Module[{t, g},
  If[FreeQ[f, Sin | Cos | Tan | Sec | Csc | Cot], Return[$Failed]];
  If[!TrueQ[0 < b <= Pi/2], Return[$Failed]];
  g = f /. {Cos[2 x] -> (1 - t^2)/(1 + t^2), Sin[2 x] -> 2 t/(1 + t^2),
            Cos[x] -> 1/Sqrt[1 + t^2], Sin[x] -> t/Sqrt[1 + t^2], Tan[x] -> t,
            Sec[x] -> Sqrt[1 + t^2], Csc[x] -> Sqrt[1 + t^2]/t, Cot[x] -> 1/t};
  If[!FreeQ[g, x], Return[$Failed]];
  (* all bases are positive for 0 < t < Tan[b] <= Infinity, so PowerExpand is exact here *)
  g = PowerExpand[g/(1 + t^2)];
  (* PowerExpand leaves an exponent such as -1 - a + (2 + 2 a)/2 unexpanded,
     so (1 + t^2)^0 survived as a spurious G factor: Cos[x]^(-2a-2) Cos[2x]^a
     became a two-G convolution with Gamma[1 + (-2 - 2 a)/2 + a] = Gamma[0] in
     it, which the numeric check rejected, instead of (1 - t^2)^a *)
  g = g /. Power[u_, e_] :> Power[u, Expand[e]];
  Roach`definite[g, t, 0, If[b === Pi/2, Infinity, Tan[b]], And[assum, 0 < t]]]

(* integration by parts: u(x) x^s with u an inverse function of x *)
Roach`ibp[f_, x_, a_, b_, assum_] := Module[{u, v, du, bt, r},
  u = Cases[f, (ArcSin | ArcCos | ArcTan | ArcCot)[_?(!FreeQ[#, x] &)], {0, Infinity}];
  If[Length[u] != 1, Return[$Failed]];
  u = u[[1]];
  v = Together[f/u];
  If[!FreeQ[v, u[[0]]], Return[$Failed]];
  (* a pinned Method -> "Roach" never hands v to the Automatic cascade: a
     rational v by Bronstein's rational algorithm, any other by Roach's own
     indefinite method (eq. 26) *)
  v = Which[
    !TrueQ[Integrate`PinnedMethodQ[]], Integrate[v, x],
    PolynomialQ[Numerator[v], x] && PolynomialQ[Denominator[v], x],
      Integrate[v, x, Method -> "BronsteinRational"],
    True, Integrate[v, x, Method -> "Roach"]];
  If[!FreeQ[v, Integrate], Return[$Failed]];
  (* the boundary terms under the call's assumptions: x^(2 n) ArcSin[x] -> 0
     at 0+ only for Re[n] > -1/2, which Limit no longer assumes *)
  bt = Limit[u v, x -> b, Direction -> "FromBelow", Assumptions -> assum] -
       Limit[u v, x -> a, Direction -> "FromAbove", Assumptions -> assum];
  If[!FreeQ[bt, Limit | Indeterminate | DirectedInfinity | ComplexInfinity], Return[$Failed]];
  du = Together[D[u, x] v];
  r = Roach`definite[du, x, a, b, assum];
  If[r === $Failed, $Failed, {bt - r[[1]], r[[2]]}]]

(* Log[c y^q] -> Log[c] + q Log[y] for y > 0 and c provably positive (the
   rescale x -> b y of a finite interval produces Log[b y]) *)
Roach`logSplit[e_, y_, assum_] := e /. Log[u_] :> With[{cq = Roach`CQ[u, y]},
    Log[cq[[1]]] + cq[[2]] Log[y] /; cq =!= $Failed && cq[[1]] =!= 1 &&
      TrueQ[Quiet[Simplify[cq[[1]] > 0, assum]]]]

(* any interval -> {value, condition} or $Failed *)
Roach`definite[f_, x_, a_, b_, assum_] := Module[{y, r, r1, r2},
  Which[
   a === b, {0, True},
   a === 0 && b === Infinity,
     r = Roach`int0oo[f, x, And[assum, x > 0]];
     If[r === $Failed, r = Roach`expSubst[f, x, assum]];
     (* not under PV: Integrate's v has a Log[1 - x] branch at the pole, so the
        boundary terms do not cancel there *)
     If[r === $Failed && !Roach`$pv, r = Roach`ibp[f, x, a, b, assum]];
     r,
   a === -Infinity && b === Infinity,
     r1 = Roach`definite[f, x, 0, Infinity, assum];
     If[r1 === $Failed, Return[$Failed]];
     r2 = Roach`definite[f /. x -> -x, x, 0, Infinity, assum];
     If[r2 === $Failed, Return[$Failed]];
     {r1[[1]] + r2[[1]], Roach`decide[r1[[2]] && r2[[2]], assum]},
   a === -Infinity,
     Roach`definite[f /. x -> -x, x, -b, Infinity, assum],
   b === Infinity,
     Roach`definite[f /. x -> x + a, x, 0, Infinity, assum],
   True,
     (* a symbolic endpoint: F(b) - F(a) by eq. 26, valid for every value of
        the endpoint the conditions allow (the rescaled route below needs the
        sign of b - a, which the assumptions often do not give) *)
     r = If[NumericQ[a] && NumericQ[b] || Roach`$pv, $Failed, Roach`upperDef[f, x, a, b, assum]];
     If[r =!= $Failed && r[[2]] === False, r = $Failed];
     (* finite: x -> a + (b - a) y on 0 < y < 1 *)
     If[r === $Failed,
       r = Roach`int0oo[Expand[Roach`logSplit[(b - a) (f /. x -> a + (b - a) y), y,
                                               And[assum, 0 < y]]] Roach`Ind0[y], y,
                        And[assum, 0 < y < 1]]];
     If[r === $Failed && a === 0, r = Roach`tanSubst[f, x, b, assum]];
     If[r === $Failed && !Roach`$pv, r = Roach`ibp[f, x, a, b, assum]];
     r]]

(* simplify the G result *)
(* G as the sum of the residues at its left poles (Mellin-Barnes closed to the
   left), for a G that FunctionExpand leaves: the PV theorem lands on the
   singular argument z = 1 of a p = q G, and with coincident b's (a log case)
   there is no Slater sum of pFq's. With
     Phi(w) = prod Gamma(b_j + w) prod Gamma(1 - a_j - w) /
              (prod Gamma(1 - b_j - w) prod Gamma(a_j + w)) z^-w,
   the left poles of one class of b's (members an integer apart, beta0 the
   lowest) are w = -beta0 - K, K = 0, 1, .... Reflecting every
   Gamma(c + w) at w = -beta0 - K + eps,
     Gamma(c - beta0 - K + eps) = Pi (-1)^K/(Sin[Pi (c - beta0 + eps)] Gamma(1 - c + beta0 + K - eps)),
   leaves a K-free trigonometric factor carrying the pole of order r, times
   Gammas of K + const - eps. The residue is the eps^-1 coefficient: the
   trigonometric Laurent coefficients times eps-derivatives of the Gamma part
   (PolyGamma in K), summed over K by Sum. K below K0, where a reflected
   Gamma is itself singular, are taken one at a time. $Failed when Sum does
   not close. Valid for |z| < 1, and at z = 1 for p = q by Abel's theorem
   when the series converges; the PV check verifies every answer. *)
Roach`gSum[MeijerG[{an_List, ap_List}, {bm_List, bq_List}, z_]] := Module[
  {cls, tot = 0, phi, w, eps, K = Roach`sumK, b0, cterms, dterms, r, K0, trig, gam, tc, gen, sgn, small, out},
  phi[ww_] := Times @@ (Gamma[# + ww] & /@ bm) Times @@ (Gamma[1 - # - ww] & /@ an) /
              (Times @@ (Gamma[1 - # - ww] & /@ bq) Times @@ (Gamma[# + ww] & /@ ap)) z^(-ww);
  (* classes of b's an integer apart *)
  cls = {};
  Do[With[{i = SelectFirst[Range[Length[cls]], IntegerQ[Simplify[b - cls[[#, 1]]]] &, 0]},
       If[i === 0, AppendTo[cls, {b}], cls[[i]] = Append[cls[[i]], b]]], {b, bm}];
  Catch[
   Do[
     b0 = First[SortBy[cl, Simplify[# - cl[[1]]] &]];
     (* {c, sigma}: Gamma(c + w)^sigma; {d, sigma}: Gamma(d - w)^sigma *)
     cterms = Join[{#, 1} & /@ bm, {#, -1} & /@ ap];
     dterms = Join[{1 - #, 1} & /@ an, {1 - #, -1} & /@ bq];
     r = Total[If[IntegerQ[Simplify[#[[1]] - b0]], #[[2]], 0] & /@ cterms];
     K0 = Max[Join[{0},
       Cases[cterms, {c_, _} /; IntegerQ[Simplify[c - b0]] :> Simplify[c - b0]],
       Cases[dterms, {d_, _} /; IntegerQ[Simplify[d + b0]] :> 1 - Simplify[d + b0]]]];
     (* K < K0 one at a time *)
     Do[small = Quiet[SeriesCoefficient[phi[-b0 - k + eps], {eps, 0, -1}]];
        If[!FreeQ[small, SeriesCoefficient | Indeterminate | ComplexInfinity], Throw[$Failed]];
        tot += small, {k, 0, K0 - 1}];
     If[r > 0,
       trig = Times @@ ((Pi/Sin[Pi (Simplify[#[[1]] - b0] + eps)])^#[[2]] & /@ cterms);
       gam = Times @@ ((Gamma[1 - #[[1]] + b0 + K - eps]^(-#[[2]])) & /@ cterms) *
             Times @@ ((Gamma[#[[1]] + b0 + K - eps]^#[[2]]) & /@ dterms) z^(b0 + K - eps);
       sgn = (-1)^(K Total[cterms[[All, 2]]]);
       tc = Quiet[CoefficientList[Normal[Series[trig eps^r, {eps, 0, r - 1}]], eps]];
       If[!VectorQ[tc] || !FreeQ[tc, Series], Throw[$Failed]];
       tc = PadRight[tc, r];
       gen = sgn Sum[tc[[r - j]] (D[gam, {eps, j}] /. eps -> 0)/j!, {j, 0, r - 1}];
       (* PolyGamma differences at arguments an integer apart collapse *)
       gen = Internal`CPUTimeConstrained[Simplify[FunctionExpand[gen]], 5, gen];
       (* the summand and the bounds injected: Sum holds its arguments *)
       out = With[{sg = gen, k0 = K0}, Quiet[Sum[sg, {Roach`sumK, k0, Infinity}]]];
       If[!FreeQ[out, Sum | DirectedInfinity | ComplexInfinity | Indeterminate], Throw[$Failed]];
       tot += out],
     {cl, cls}];
   tot]]
Roach`gSum[_] := $Failed

(* the residue sum for each MeijerG FunctionExpand left, under PV; for
   |z| > 1 that of G(z) = G'(1/z) (a -> 1 - b, b -> 1 - a), i.e. the right
   poles *)
Roach`gFlip[MeijerG[{an_, ap_}, {bm_, bq_}, z_]] := MeijerG[{1 - bm, 1 - bq}, {1 - an, 1 - ap}, 1/z]
Roach`gResidues[r_] := r /. HoldPattern[g : MeijerG[{_List, _List}, {_List, _List}, z_?NumericQ]] :>
  With[{s = Which[TrueQ[Abs[z] <= 1], Roach`gSum[g], TrueQ[Abs[z] > 1], Roach`gSum[Roach`gFlip[g]],
                  True, $Failed]},
    s /; s =!= $Failed]

Roach`finish[v_, assum_] := Module[{r = FunctionExpand[v]},
  (* parameters as one fraction: (1 + a)/2 + v/2 -> (1 + a + v)/2, so that
     coincident pFq parameters cancel *)
  r = r /. {HypergeometricPFQ[al_List, bl_List, z_] :> HypergeometricPFQ[Together /@ al, Together /@ bl, z],
            Hypergeometric2F1[a1_, a2_, b1_, z_] :> Hypergeometric2F1[Together[a1], Together[a2], Together[b1], z],
            Hypergeometric1F1[a1_, b1_, z_] :> Hypergeometric1F1[Together[a1], Together[b1], z],
            Hypergeometric0F1[b1_, z_] :> Hypergeometric0F1[Together[b1], z],
            Gamma[u_] :> Gamma[Together[u]]};
  If[Roach`$pv && !FreeQ[r, MeijerG], r = FunctionExpand[Roach`gResidues[r]]];
  r = Internal`CPUTimeConstrained[Refine[r, assum], 3, r];
  If[FreeQ[r, MeijerG | HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1],
    r = Internal`CPUTimeConstrained[Simplify[r, assum], 5, r],
    (* the coefficient around a MeijerG / pFq that stays (Sqrt[2] Sqrt[2 Pi]
       -> 2 Sqrt[Pi]), each such function frozen as an opaque symbol *)
    With[{rules = (# -> Unique["Roach`h"]) & /@
                  DeleteDuplicates[Cases[r, _MeijerG | _HypergeometricPFQ | _Hypergeometric0F1 | _Hypergeometric1F1 | _Hypergeometric2F1, {0, Infinity}]]},
      r = Internal`CPUTimeConstrained[Simplify[r /. rules, assum], 3, r /. rules] /. (Reverse /@ rules)]];
  r]

(* Check an answer numerically at points of the assumptions (and of the
   answer's own condition). A quadrature can itself be wrong on an
   oscillatory integrand, so the answer passes at a point when it agrees
   with EITHER of two independent evaluations: the default NIntegrate, or
   Gauss-Kronrod over a split of the interval. Each is capped in time. The
   points are generic (Roach`genericPt), never a special value such as 1:
   the first candidate the assumptions allow, and a second one with another
   sign pattern or off the real line (Roach`otherPt) -- a single point gave
   every parameter one sign, so an answer right for b > 0 and wrong for
   b < 0 passed (Abs[b]/(a^2 + b^2) for E^(-a x) Sin[b x]). An answer that
   is not numeric at the first point is rejected. When no point satisfies
   the assumptions the answer is unchecked, and declines: assumptions such
   as Im[a] > 0 have no real point, and the wrong MeijerG answer for
   1/((x^2 + 1) (x - a)) was served unchecked. When neither quadrature gives
   a number the check is inconclusive and does not reject. *)
Roach`splitPts[a_, b_] := Which[
  a === -Infinity || b === -Infinity, {a, b},
  b === Infinity, Join[{a}, a + {1, 4, 16, 64, 256}, {Infinity}],
  True, Subdivide[a, b, 4]]
(* real variables: i + k + 1 + 2/7 + 1/(11 i + 3) (fractional part in
   (0.28, 0.36]), never an integer or a half-integer, distinct per variable *)
Roach`gen[i_, k_] := i + k + 1 + 2/7 + 1/(11 i + 3);
Roach`isInt[vars_, assum_] := (!FreeQ[assum, Element[#, Integers]]) & /@ vars
(* complex candidates, one per quadrant (integer variables stay integers) *)
Roach`complexCands[vars_, isInt_] := Table[
  Thread[vars -> MapThread[If[#2, 2 + #1, sr Roach`gen[#1, 0] + si I (1/3 + 1/(5 #1 + 2))] &,
                           {Range[Length[vars]], isInt}]],
  {sr, {1, -1}}, {si, {1, -1}}] // Flatten[#, 1] &
(* mixed candidates for at most three variables: each variable positive,
   negative, in (0, 1), in one of the four complex quadrants, or complex
   with a small real part of either sign, every
   combination, those with fewer non-positive choices first (a > 0 && b < 0,
   or s in (0, 1) with Im[b] > 0, has no uniform candidate) *)
Roach`mixedCands[vars_, isInt_] := Module[{n = Length[vars], opts, combos},
  If[n > 3, Return[{}]];
  opts[i_] := If[isInt[[i]], {2 + i, -2 - i},
    {Roach`gen[i, 0], -Roach`gen[i, 0], (3 + 2 i)/(11 + 3 i),
     Roach`gen[i, 0] + I (1/3 + 1/(5 i + 2)), Roach`gen[i, 0] - I (1/3 + 1/(5 i + 2)),
     -Roach`gen[i, 0] + I (1/3 + 1/(5 i + 2)), -Roach`gen[i, 0] - I (1/3 + 1/(5 i + 2)),
     (3 + 2 i)/(11 + 3 i) + I (1/3 + 1/(5 i + 2)), -(3 + 2 i)/(11 + 3 i) + I (1/3 + 1/(5 i + 2))}];
  combos = Tuples[Table[Range[Length[opts[i]]], {i, n}]];
  combos = SortBy[combos, {Count[#, k_ /; k > 1] &, Total[#] &}];
  Thread[vars -> MapIndexed[opts[#2[[1]]][[#1]] &, #]] & /@ combos]
(* a point satisfying the assumptions, away from the special values 0, 1, 2
   at which a lost factor such as Log[z] or z^s would go unseen: generic
   rationals first, then complex ones, then mixed signs and quadrants,
   FindInstance only when none of them satisfies assum (its points are
   special values such as b = -1, where an answer can have a removable
   0/0) *)
Roach`genericPt[vars_, assum_] := Module[{cands, pt, isInt, gen = Roach`gen},
  (* a variable assumed integer gets a generic integer (3, 4, ...), not 1 *)
  isInt = Roach`isInt[vars, assum];
  (* the positive generic values; then the negatives; then values in (0, 1) *)
  cands = Table[Thread[vars -> MapThread[If[#2, 2 + #1 + k, gen[#1, k]] &,
                                         {Range[Length[vars]], isInt}]], {k, 0, 3}];
  cands = Join[cands,
    {Thread[vars -> MapThread[If[#2, -2 - #1, -gen[#1, 0]] &, {Range[Length[vars]], isInt}]],
     Thread[vars -> MapThread[If[#2, 2 + #1, (3 + 2 #1)/(11 + 3 #1)] &, {Range[Length[vars]], isInt}]]},
    Roach`complexCands[vars, isInt], Roach`mixedCands[vars, isInt]];
  Do[If[TrueQ[Quiet[Simplify[assum /. c]]], Return[c, Module]], {c, cands}];
  pt = Quiet[FindInstance[assum, vars, Reals]];
  If[MatchQ[pt, {{__Rule}, ___}], First[pt], $Failed]]
(* a second point of the assumptions, other than pt: one variable's sign
   flipped at a time, then the complex candidates, then the mixed ones (a
   real a > 0 beside a complex b in either half of Im[b] > 0); $Failed when
   none *)
Roach`otherPt[vars_, assum_, pt_] := Module[{isInt = Roach`isInt[vars, assum], n = Length[vars], cands},
  cands = Join[
    Table[Thread[vars -> MapThread[If[#2, 2 + #1, If[#1 == j, -1, 1] Roach`gen[#1, 0]] &,
                                   {Range[n], isInt}]], {j, n}],
    Roach`complexCands[vars, isInt], Roach`mixedCands[vars, isInt]];
  SelectFirst[cands, # =!= pt && TrueQ[Quiet[Simplify[assum /. #]]] &, $Failed]]
Roach`agrees[vv_, ni_] := NumericQ[ni] && Abs[vv - ni] < 10^-8 (1 + Abs[ni])
(* the check at one point: True (agrees or inconclusive), False (disagrees),
   NoValue (the answer has no numeric value there) *)
Roach`verifyAt[f_, x_, a_, b_, val_, pt_] := Module[{vv, n1, n2, fa, aa, bb},
  vv = Quiet[N[val /. pt]];
  If[!NumericQ[vv], Return[NoValue]];
  fa = f /. pt; aa = a /. pt; bb = b /. pt;
  (* Block[{x}, ...]: the variable is restored even when a time cap aborts
     the quadrature mid-sample *)
  n1 = Block[{x}, Quiet[Internal`CPUTimeConstrained[NIntegrate[fa, {x, aa, bb}], 5, $Failed]]];
  If[Roach`agrees[vv, n1], Return[True]];
  n2 = Block[{x}, Quiet[Internal`CPUTimeConstrained[
         With[{p = Roach`splitPts[aa, bb]},
           Total[Table[NIntegrate[fa, {x, p[[i]], p[[i + 1]]}], {i, Length[p] - 1}]]], 5, $Failed]]];
  If[Roach`agrees[vv, n2], Return[True]];
  (* a machine quadrature of an oscillatory integrand (StruveH[0, b x]/(1 + x^2))
     can be good to 1e-6 only; agreement to 1e-5 is no wrong branch, which
     differs at O(1) *)
  If[Roach`agreesLoose[vv, n1] || Roach`agreesLoose[vv, n2], Return[True]];
  (* both quadratures inconclusive -> do not reject; any numeric disagreement -> reject *)
  !(NumericQ[n1] || NumericQ[n2])]
Roach`agreesLoose[vv_, ni_] := NumericQ[ni] && Abs[vv - ni] < 10^-5 (1 + Abs[ni])
Roach`verify[f_, x_, a_, b_, val_, assum_] := Module[{vars, pt, p2, r},
  vars = Complement[Cases[{f, val, a, b}, _Symbol?(!ValueQ[#] && Context[#] === "Global`" &), Infinity], {x}];
  If[vars === {}, Return[TrueQ[Roach`verifyAt[f, x, a, b, val, {}]]]];
  (* the point is drawn for every symbol the assumptions name, so that an
     assumption on a symbol the integral lacks (b in a < 0 < b for
     Int_a^0) cannot leave it without a point *)
  vars = Join[vars, Complement[Cases[{assum}, _Symbol?(!ValueQ[#] && Context[#] === "Global`" &), Infinity],
                                Append[vars, x]]];
  pt = Roach`genericPt[vars, assum];
  If[pt === $Failed, Return[False]];
  (* an answer with no value at a point the assumptions allow (a removable
     Gamma pole at integer n, a pFq N cannot continue) is not usable there *)
  r = Roach`verifyAt[f, x, a, b, val, pt];
  If[r =!= True, Return[False]];
  p2 = Roach`otherPt[vars, assum, pt];
  If[p2 === $Failed, Return[True]];
  r = Roach`verifyAt[f, x, a, b, val, p2];
  r =!= False]

(* ---------------------------------------------------------------- *)
(* Principal-value check: symmetric excision about every real pole   *)
(* ---------------------------------------------------------------- *)

(* the real poles of fa (numeric but for x) inside (aa, bb): the real roots
   of every base B of a negative power B^e in fa; a pure power of x is
   dropped (its pole is at the endpoint 0 or outside). $Failed when such a
   base is not a polynomial, since then the poles are not known. A pole of a
   sum of fractions is a pole of one of them, so no Together (which would
   also expand x^(9/14) (1 - x) into a non-polynomial). *)
Roach`pvPoles[fa_, x_, aa_, bb_] := Module[{bs, rs},
  bs = Cases[{fa}, Power[B_, e_ /; NumericQ[e] && TrueQ[e < 0]] :> B, Infinity];
  bs = DeleteDuplicates[Select[bs, !FreeQ[#, x] && !MatchQ[#, x | Power[x, _]] &]];
  If[!And @@ (PolynomialQ[#, x] & /@ bs), Return[$Failed]];
  rs = Flatten[Quiet[x /. NSolve[# == 0, x]] & /@ bs];
  If[!VectorQ[rs, NumberQ], Return[$Failed]];
  rs = Re /@ Select[rs, Abs[Im[#]] < 10^-10 &];
  rs = Select[rs, N[aa] < # < N[bb] &];
  Union[rs, SameTest -> (Abs[#1 - #2] < 10^-8 &)]]

(* PV quadrature with symmetric excision: on [p - d, p + d] the integral is
   int_0^d (f(p + u) + f(p - u)) du, whose integrand is bounded (the 1/u
   parts cancel); the rest of the interval is ordinary. *)
Roach`pvQuad[fa_, x_, aa_, bb_, poles_] := Module[{d, fin, pts, tot = 0, u, lo, hi, i, gap},
  fin = Select[Join[{aa}, poles, {bb}], NumericQ];
  gap = Min[Differences[N[fin]]];
  d = Min[1/2, gap/3];
  pts = Join[{aa}, Flatten[{# - d, # + d} & /@ poles], {bb}];
  Do[lo = pts[[2 i - 1]]; hi = pts[[2 i]];
     tot += If[hi === Infinity && NumericQ[lo],
               With[{sp = Join[{lo}, lo + {1, 4, 16, 64, 256}, {Infinity}]},
                 Total[Table[NIntegrate[fa, {x, sp[[j]], sp[[j + 1]]}], {j, Length[sp] - 1}]]],
               NIntegrate[fa, {x, lo, hi}]],
     {i, Length[pts]/2}];
  Do[tot += NIntegrate[(fa /. x -> p + u) + (fa /. x -> p - u), {u, 0, d}], {p, poles}];
  tot]

(* Under PV every answer must agree with the PV quadrature; an unknown pole
   set, a non-numeric quadrature or no assumption point rejects. *)
Roach`verifyPV[f_, x_, a_, b_, val_, assum_] := Module[{vars, pt, vv, fa, aa, bb, poles, n1},
  vars = Complement[Cases[{f, val, a, b}, _Symbol?(!ValueQ[#] && Context[#] === "Global`" &), Infinity], {x}];
  pt = If[vars === {}, {}, Roach`genericPt[vars, assum]];
  If[pt === $Failed, Return[False]];
  vv = Quiet[N[val /. pt]];
  If[!NumberQ[vv], Return[False]];
  fa = f /. pt; aa = a /. pt; bb = b /. pt;
  If[aa === -Infinity, Return[False]];
  poles = Roach`pvPoles[fa, x, aa, bb];
  If[poles === $Failed, Return[False]];
  n1 = Block[{x}, Quiet[Internal`CPUTimeConstrained[Roach`pvQuad[fa, x, aa, bb, poles], 10, $Failed]]];
  NumberQ[n1] && TrueQ[Roach`agrees[vv, n1]]]

(* ---------------------------------------------------------------- *)
(* A variable upper limit and antiderivatives: Adamchik and Marichev *)
(* (ISSAC '90) eq. 26                                                *)
(* ---------------------------------------------------------------- *)

(* THEOREM (Adamchik-Marichev eq. 26; PBM vol. 3 2.24.2.2).
     int_0^y t^(alpha-1) G^{m,n}_{p,q}(w t | a; b) dt
       = y^alpha G^{m,n+1}_{p+1,q+1}(w y | 1 - alpha, a; b_1..b_m, -alpha, b_{m+1}..b_q).
   For x^s G(c x^q) put t = x^q (q > 0, after G(z) = G'(1/z) when q < 0):
   alpha = (s + 1)/q, with the factor 1/q and y^q in the argument.

   VALIDITY of the definite form. The integral converges at 0 iff
   Re(alpha + b_j) > 0 for j <= m. With p < q every residue series of the G
   converges for all z and integrates term by term. With p = q the series
   converges only for |z| < 1, but delta = m + n - (p + q)/2 > 0 and
   |arg w| < delta Pi make the G analytic along the ray through w y, so both
   sides continue analytically from small y. p > q, and p = q with
   delta <= 0, decline.

   ANTIDERIVATIVE. Both sides are analytic in alpha, so the right side is an
   antiderivative of the integrand wherever it is defined, whether or not
   the integral converges at 0. It is undefined when alpha + b_j is a
   nonpositive integer for some j <= m: the new a-parameter 1 - alpha and that
   b_j are then an integer apart in the wrong order, a Gamma pole of the
   Mellin-Barnes integrand on both sides of the contour (int dx/x is the
   simplest case). Those decline. *)
Roach`upper[K_, s_, g0_Roach`g, y_, indef_, rt0_ : $Failed] := Module[
  {g = g0, sq, al, m, n, p, q, an, ap, bm, bq, c, qq, ok, rt = rt0},
  sq = Roach`sgn[g[[5]]];
  If[sq == 0, Return[$Failed]];
  (* G(1/z): the root of the flipped argument is 1/u *)
  If[sq < 0, g = Roach`flip[g]; If[rt =!= $Failed, rt = {1/rt[[1]], rt[[2]]}]];
  {m, n, p, q} = Roach`mnpq[g];
  {an, ap} = g[[2]]; {bm, bq} = g[[3]]; c = g[[4]]; qq = g[[5]];
  al = Together[(s + 1)/qq];
  If[AnyTrue[bm, With[{d = Together[al + #]}, IntegerQ[d] && d <= 0] &], Return[$Failed]];
  ok = Which[indef, True,
             p < q, True,
             p == q && TrueQ[Roach`delta[g] > 0], Abs[Arg[c]] < Roach`delta[g] Pi,
             True, False];
  If[ok === False, Return[$Failed]];
  {K g[[1]]/qq y^(s + 1) If[rt === $Failed,
     Roach`argG[{Join[{1 - al}, an], ap}, {bm, Join[{-al}, bq]}, c, qq, y],
     Roach`rootG[{Join[{1 - al}, an], ap}, {bm, Join[{-al}, bq]}, rt, y]],
   If[indef, True, And[ok, And @@ ((Re[al + #] > 0) & /@ bm)]]}]

(* G(c y^q) for an integer q > 1 with c = w^q exactly: the four-argument
   MeijerG[.., w y, 1/q], whose Mellin-Barnes integrand carries (w y)^(-q s)
   rather than (c y^q)^(-s), so FunctionExpand writes its residue series in
   powers of w y (Sqrt[Pi] FresnelS[...] for Sin[x]/Sqrt[x], not radicals of
   y^2). On y > 0 the two are the same function. *)
Roach`argG[A_, B_, c_, q_, y_] := Module[{w},
  If[IntegerQ[q] && q > 1,
    w = PowerExpand[c^(1/q)];
    If[Together[w^q - c] === 0, Return[MeijerG[A, B, w y, 1/q]]]];
  MeijerG[A, B, c y^q]]

(* THE BRANCH OF THE ANTIDERIVATIVE. A table entry F(t) = C G(c0 t^k) is
   derived for t > 0. With k > 1 the right side is even in t (k = 2) or worse,
   while F(t) is not: Erf(t) = G(t^2)/Sqrt[Pi] = t E(t^2) only when
   (t^2)^(1/2) = t, i.e. Re t > 0, and J_(1/3)(2 x^2) = (x^2)^(1/3) E(x^4)
   is not G(x^4) = (x^4)^(1/6) E(x^4) once Re x < 0. An antiderivative must
   hold on the whole cut plane of the integrand, so the G of eq. 26 is written
   in the four-argument form G(u, 1/k) with u = c0^(1/k) t: the same
   Mellin-Barnes integral with (c0 t^k)^(-s) read as u^(-k s), so its residue
   series are powers of u, a constant multiple of the kernel's own argument t,
   and every x^a factor keeps the branch of t (for t > 0 the two forms agree,
   since arg u = Arg[c0]/k; both sides are then analytic in t).
   Roach`kernelRoot[F, g, x] -> {u, k} for the factor F whose G form is g, or
   $Failed (then Roach`argG's form is kept): t is an x-monomial argument of F
   with c x^q == c0 t^k, k a positive integer and c0 free of x. For k = 1 the
   G stays three-argument at u = c0 t = c x^q: ExpIntegralE[a, x^2] is a G of
   x^2 itself, and Roach`argG's G(x, 1/2) would read (x^2)^(a-1) as x^(2a-2). *)
Roach`kernelRoot[F_, g_Roach`g, x_] := Module[{c = g[[4]], q = g[[5]], ts, cq, k, c0, r = $Failed},
  (* candidates: the x-monomial arguments of the function heads (and of a sum,
     for (b + t)^a and Log[1 + t]), and an exponent of E; never a factor or
     the base of a power, which is part of t rather than t (x inside x^2) *)
  ts = Join[
    Cases[{F}, (h_ /; !MatchQ[h, Times | Power | List])[a___] :> {a}, {0, Infinity}],
    Cases[{F}, Power[E, a_] :> {a}, {0, Infinity}]];
  ts = Select[DeleteDuplicates[Flatten[ts, 1]], !FreeQ[#, x] && Roach`CQ[#, x] =!= $Failed &];
  Do[cq = Roach`CQ[t, x];
     k = Together[q/cq[[2]]];
     If[IntegerQ[k] && k >= 1,
       c0 = Together[c/cq[[1]]^k];
       If[FreeQ[c0, x] && c0 =!= 0,
         r = {If[TrueQ[c0 > 0], PowerExpand[c0^(1/k)], c0^(1/k)] t, k}; Break[]]],
     {t, ts}];
  r]

(* the G of an antiderivative on the branch of the root {u, k} (see above) *)
Roach`rootG[A_, B_, {u_, k_}, y_] := With[{v = u /. Roach`$x -> y},
  If[k === 1, MeijerG[A, B, v], MeijerG[A, B, v, 1/k]]]

(* one term C x^s F(c x^q) (or C x^s) -> {F(y) = int_0^y, condition} or $Failed *)
Roach`upperTerm[f_, x_, y_, assum_, indef_] := Module[{C, s, rest, gs},
  Roach`$assum = assum;
  {C, s, rest} = Roach`split[f, x];
  rest = Roach`mergePairs[Roach`prepRest[rest, x], x, 1];
  Which[
    rest === {},
      Which[!TrueQ[s == -1], {C y^(s + 1)/(s + 1), If[indef, True, Re[s] > -1]},
            indef, {C Log[y], True},
            True, $Failed],
    Length[rest] == 1,
      gs = Roach`GForm[rest[[1]], x];
      If[!ListQ[gs] || Length[gs] != 1, $Failed,
        Block[{Roach`$x = x},
          Roach`upper[C, s, gs[[1]], y, indef, Roach`kernelRoot[rest[[1]], gs[[1]], x]]]],
    True, $Failed]]

(* int_a^b f for a finite interval with a symbolic endpoint, 0 <= a:
   F(b) - F(a) with F(y) = int_0^y f by eq. 26, term by term *)
Roach`upperDef[f_, x_, a_, b_, assum_] := Module[{ts, rs, F, y = Unique["Roach`y"]},
  If[!(a === 0 || TrueQ[Quiet[Refine[a >= 0, assum]]]), Return[$Failed]];
  ts = Expand[f];
  ts = If[Head[ts] === Plus, List @@ ts, {ts}];
  rs = Roach`upperTerm[#, x, y, And[assum, x > 0], False] & /@ ts;
  If[MemberQ[rs, $Failed], Return[$Failed]];
  F = Total[rs[[All, 1]]];
  (* the G forms of the table hold for x > 0 (Erf[t] is G(t^2)/Sqrt[Pi],
     even in t), so the interval must lie in x >= 0 *)
  {(F /. y -> b) - If[a === 0, 0, F /. y -> a],
   Roach`decide[And[If[a === 0, b >= 0, b >= a], And @@ rs[[All, 2]]], assum]}]

(* an antiderivative is checked by differentiating it: PossibleZeroQ, with x
   complex and the parameters under their assumptions, or, when it does not
   decide in its budget, the residual at generic points (in x > 0 and the
   parameters' assumptions, and off the real axis) relative to the integrand.
   A residual that is not a number rejects. *)
Roach`verifyD[f_, x_, F_, assum_] := Module[{d, vars, pt, pts, ok = True, pz},
  d = D[F, x] - f;
  vars = Complement[Cases[{f, F}, _Symbol?(!ValueQ[#] && Context[#] === "Global`" &), Infinity], {x}];
  (* x has no assumption, so PossibleZeroQ samples it over the complex plane,
     where a G form of the wrong branch fails (Sqrt[x] BesselJ[1/3, 2 x^2] ->
     x^(13/6) pFq(-x^4) is right on x > 0 only); its False is a sampled
     non-zero residual and rejects, its True accepts *)
  pz = Quiet[Internal`CPUTimeConstrained[PossibleZeroQ[d, Assumptions -> assum], 5, $Failed]];
  If[pz === False, Return[False]];
  If[pz === True, Return[True]];
  pt = Roach`genericPt[Join[{x}, vars], And[assum, x > 0]];
  If[pt =!= $Failed && !Roach`offAxisOK[d, f, x, pt], Return[False]];
  If[pt === $Failed, Return[False]];
  pts = {pt, pt /. (x -> v_) :> (x -> v/3)};
  Do[With[{r = Quiet[N[d /. p0, 30]], s0 = Quiet[N[f /. p0, 30]]},
       If[!NumericQ[r] || !NumericQ[s0] || !(Abs[r] < 10^-12 (1 + Abs[s0])), ok = False]],
     {p0, pts}];
  (* and at x < 0 when the integrand is defined there: the G forms are
     x > 0 forms, and an antiderivative must not be one only on x > 0
     (Sqrt[x^2] for x) *)
  If[ok, With[{p0 = pt /. (x -> v_) :> (x -> -v)},
    With[{s0 = Quiet[N[f /. p0, 30]]},
      If[NumericQ[s0] && TrueQ[Im[s0] == 0],
        With[{r = Quiet[N[d /. p0, 30]]},
          If[!NumericQ[r] || !(Abs[r] < 10^-12 (1 + Abs[s0])), ok = False]]]]]];
  (* and across the PARAMETERS: genericPt gives every variable one sign
     pattern, and x > 0 then rules out the negative one, so a parameter was only
     ever sampled on one side.  An answer valid on part of the parameter range
     (Sqrt[c + b x^4] -> Sqrt[c] Sqrt[1 + b x^4/c], right for c > 0 and -f for
     c < 0 once 1 + b x^4/c < 0: x^2 Sqrt[-1 + a + 2 x^4] at a = 1/2) passed.
     Each parameter candidate the assumptions allow is tried with x at the
     generic value and three times it; a clear nonzero residual rejects, a
     point where the answer has no value (a pole) is inconclusive. *)
  If[ok && vars =!= {}, Module[{xv = x /. pt, pps},
    pps = Roach`paramPts[vars, And[assum, x > 0] /. x -> xv];
    Do[Do[With[{p0 = Append[pp, x -> xs]},
          With[{r = Quiet[N[d /. p0, 30]], s0 = Quiet[N[f /. p0, 30]]},
            If[NumericQ[r] && NumericQ[s0] && !(Abs[r] < 10^-12 (1 + Abs[s0])),
              ok = False; Break[]]]],
        {xs, {xv, 3 xv}}];
      If[!ok, Break[]],
      {pp, pps}]]];
  ok]

(* d = D[F, x] - f at x = r E^(I theta), theta = +-Pi/3, +-2 Pi/3 (r the
   generic x of pt, parameters as in pt): False on a clear non-zero residual
   relative to the integrand; a point where either has no value, or that does
   not evaluate in a second, is inconclusive *)
Roach`offAxisOK[d_, f_, x_, pt_] := Module[{r = x /. pt, rest = DeleteCases[pt, x -> _], ok = True},
  Do[With[{p0 = Append[rest, x -> r Exp[I th]]},
       With[{rv = Quiet[Internal`CPUTimeConstrained[N[d /. p0, 30], 2, $Failed]],
             s0 = Quiet[Internal`CPUTimeConstrained[N[f /. p0, 30], 2, $Failed]]},
         If[NumericQ[rv] && NumericQ[s0] && !(Abs[rv] < 10^-12 (1 + Abs[s0])),
           ok = False; Break[]]]],
     {th, {Pi/3, 2 Pi/3, -2 Pi/3, -Pi/3}}];
  ok]

(* the parameter assignments among genericPt's candidates (positive generic,
   negative, in (0, 1)) that satisfy assum; x is already substituted *)
Roach`paramPts[vars_, assum_] := Module[{gen, cands},
  gen[i_, k_] := i + k + 1 + 2/7 + 1/(11 i + 3);
  cands = Join[
    Table[Thread[vars -> (gen[#, k] & /@ Range[Length[vars]])], {k, 0, 1}],
    {Thread[vars -> (-gen[#, 0] & /@ Range[Length[vars]])],
     Thread[vars -> ((3 + 2 #)/(11 + 3 #) & /@ Range[Length[vars]])],
     Thread[vars -> ((-3 - 2 #)/(11 + 3 #) & /@ Range[Length[vars]])]}];
  Select[cands, TrueQ[Quiet[Simplify[assum /. #]]] &]]

(* Integrate[f, x, Method -> "Roach"]: an antiderivative by eq. 26, term by
   term over the expanded integrand, each term a power of x times at most one
   factor with a G form. The result goes through FunctionExpand; one that is
   still a MeijerG declines, as does one that fails Roach`verifyD. *)
Roach`RunIndefinite[f_, x_, assum0_, namedOnly_ : False] := Module[{assum = And[assum0, x > 0], ts, rs, F0, F},
  ts = Expand[f];
  ts = If[Head[ts] === Plus, List @@ ts, {ts}];
  rs = Roach`upperTerm[#, x, x, assum, True] & /@ ts;
  If[MemberQ[rs, $Failed], Return[$Failed]];
  (* the G of eq. 26 is on the kernel's branch (Roach`kernelRoot), so F0 holds
     on the cut plane. Its finished form under x > 0 is the simplest, but x > 0
     licenses Sqrt[x^2] -> x, and FunctionExpand's named forms need not hold
     off x > 0 (Erfi[Sqrt[-I x]]/(-I x)^(3/2) for x^(3/2) 1F2(3/4; 7/4, 3/2;
     -x^2/4)); each candidate is checked on the cut plane by Roach`verifyD,
     in the order: finished under x > 0, finished without it, F0 itself. *)
  F0 = Total[rs[[All, 1]]];
  (* a caller that rejects hypergeometric answers (see integrate.c) *)
  If[TrueQ[namedOnly] && FreeQ[F0, MeijerG] &&
     !FreeQ[F0, HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1],
    Return[$Failed]];
  F = Roach`finish[F0, assum];
  If[FreeQ[F, MeijerG] && Roach`verifyD[f, x, F, assum0], Return[F]];
  With[{F2 = Roach`finish[F0, assum0]},
    If[F2 =!= F && FreeQ[F2, MeijerG] && Roach`verifyD[f, x, F2, assum0], Return[F2]]];
  If[F =!= F0 && FreeQ[F0, MeijerG] && Roach`verifyD[f, x, F0, assum0], Return[F0]];
  $Failed]

Roach`Run[f_, x_, a_, b_, assum_] := Module[{r, v, c},
  r = Roach`definite[f, x, a, b, assum];
  If[r === $Failed, Return[$Failed]];
  {v, c} = r;
  v = Roach`finish[v, assum];
  (* the points are drawn from the assumptions AND the answer's condition:
     a ConditionalExpression is only claimed where its condition holds *)
  If[!If[Roach`$pv, Roach`verifyPV, Roach`verify][f, x, a, b, v, If[c === True, assum, assum && c]],
    Return[$Failed]];
  If[c === True, v, ConditionalExpression[v, c]]]

(* The early slot of the automatic cascade (before Newton-Leibniz and
   DiffUnderInt). Those stages run a whole nested cascade per antiderivative
   attempt or parameter derivative, and on a product of a higher
   transcendental function with powers and binomials they grind: the
   Adamchik-Marichev demo int_0^1 x^(p-1) (1 - x^2)^(b-1) J_v(c x) dx spent
   over 60 s there and is a two-G integral Roach`Run closes in about one.
   So that class comes here first. Roach`coveredQ is a cheap syntactic
   screen: every term of the expanded integrand has at most two factors,
   each with a single-G form, and at least one factor is a higher
   transcendental function (an elementary integrand keeps the elementary
   route and its form). *)
Roach`$special = BesselJ | BesselY | BesselI | BesselK | StruveH | StruveL | Erf | Erfc | Erfi |
  ExpIntegralEi | ExpIntegralE | SinIntegral | CosIntegral | SinhIntegral | Gamma | FresnelS |
  FresnelC | EllipticK | EllipticE | HypergeometricPFQ | Hypergeometric0F1 |
  Hypergeometric1F1 | Hypergeometric2F1 | HypergeometricU | MeijerG;
Roach`coveredQ[f_, x_] := Module[{ts = Expand[f], ok = True, special = False},
  ts = If[Head[ts] === Plus, List @@ ts, {ts}];
  Do[Module[{C, s, rest},
       {C, s, rest} = Roach`split[t, x];
       rest = Roach`prepRest[rest, x];
       rest = Flatten[rest /. Power[h_, 2] /; !MatchQ[h, _Plus | E] &&
           !ListQ[Quiet[Roach`GForm1[h^2, x]]] && ListQ[Quiet[Roach`GForm1[h, x]]] :> {h, h}];
       rest = Roach`mergePairs[rest, x, 2];
       If[Length[rest] > 2 || !And @@ (MatchQ[Quiet[Roach`GForm1[#, x]], {_}] & /@ rest),
         ok = False; Break[]];
       If[!FreeQ[rest, Roach`$special], special = True]],
     {t, ts}];
  ok && special]
Roach`RunEarly[f_, x_, a_, b_, assum_] :=
  If[TrueQ[Quiet[Roach`coveredQ[f, x]]], Roach`Run[f, x, a, b, assum], $Failed]

(* the Cauchy principal value (Integrate[..., PrincipalValue -> True]) *)
Roach`RunPV[f_, x_, a_, b_, assum_] := Block[{Roach`$pv = True}, Roach`Run[f, x, a, b, assum]]

(* ---------------------------------------------------------------- *)
(* MeijerGReduce[expr, x]: the public face of the GForm table       *)
(* ---------------------------------------------------------------- *)

(* expr rewritten with each factor that has a G form replaced by
     C Inactive[MeijerG][{{an}, {ap}}, {{bm}, {bq}}, w]        (argument c x)
     C Inactive[MeijerG][{{an}, {ap}}, {{bm}, {bq}}, w, 1/q]   (argument c x^q)
   for x > 0 -- the half line the table (PBM vol. 3 sec. 8.4) is written for.
   In the four-argument form w = c^(1/q) x with w^q = c x^q exactly; that is
   only certain for an integer q, so a fractional q keeps the three-argument
   form with argument c x^q. Activate turns either back into MeijerG, which
   evaluates both forms (MeijerG[a, b, w, r] = MeijerG[a, b, w^(1/r)]).

   Sums are mapped term by term; in a product, constants and powers of x stay
   outside and each other factor is converted on its own, so a product of two
   transcendental factors is a product of two G functions. A positive integer
   power of a convertible factor is that power of its G. UnitStep[1 - x] is
   G^{1,0}_{1,1}(x | 1; 0); with a (1 - x^q)^(a-1) or Log[x^q] factor it is one
   G. A factor with no G form is kept as it is; $Failed when no factor of the
   expression has one (the builtin then returns unevaluated). *)

Roach`mgInactive[Roach`g[C_, {an_, ap_}, {bm_, bq_}, c_, q_], x_] := Module[{w},
  If[q === 1, Return[C Inactive[MeijerG][{an, ap}, {bm, bq}, c x]]];
  If[IntegerQ[q],
    w = PowerExpand[c^(1/q)];
    If[Together[w^q - c] === 0,
      Return[C Inactive[MeijerG][{an, ap}, {bm, bq}, w x, 1/q]]]];
  C Inactive[MeijerG][{an, ap}, {bm, bq}, c x^q]]

(* one factor -> its G form (an expression) or $Failed *)
Roach`mgFactor[f_, x_] := Module[{gs = Roach`mgWhole[f, x], b},
  If[gs === $Failed && MatchQ[f, Power[_, _Integer?Positive]] && !MatchQ[f, Power[_Plus, _]],
    b = Roach`mgFactor[f[[1]], x];
    If[b =!= $Failed, gs = b^f[[2]]]];
  gs]
Roach`mgWhole[f_, x_] := Module[{gs = Quiet[Roach`GForm1[f, x]]},
  If[!ListQ[gs] || gs === {} || !And @@ (MatchQ[#, _Roach`g] & /@ gs), Return[$Failed]];
  Total[Roach`mgInactive[#, x] & /@ gs]]

Roach`mgTerm[t_, x_] := Module[{fs, C = 1, out = {}, hit = False, ind, g, i, done},
  fs = Flatten[{If[Head[t] === Times, List @@ t, {t}]}];
  (* E^(a + b x + c x^2) -> E^a E^(b x) E^(c x^2) *)
  fs = Flatten[fs /. Power[E, p_Plus] /; !FreeQ[p, x] :> (Power[E, #] & /@ List @@ p)];
  ind = Count[fs, Roach`Ind0[x]];
  fs = DeleteCases[fs, Roach`Ind0[x]];
  Do[Which[
      FreeQ[fi, x], C = C fi,
      fi === x || MatchQ[fi, Power[x, _?(FreeQ[#, x] &)]], AppendTo[out, fi],
      True, AppendTo[out, {fi}]], {fi, fs}];
  (* the indicator: first try it on each factor, then on its own *)
  If[ind > 0,
    done = False;
    Do[If[ListQ[out[[i]]],
         g = Roach`mgWhole[out[[i, 1]] Roach`Ind0[x], x];
         If[g =!= $Failed, out[[i]] = g; hit = True; done = True; Break[]]],
       {i, Length[out]}];
    If[!done, g = Roach`mgWhole[Roach`Ind0[x], x]; AppendTo[out, g]; hit = True]];
  out = Replace[out, {fi_} :> With[{r = Roach`mgFactor[fi, x]},
           If[r === $Failed, fi, (hit = True; r)]], {1}];
  {hit, C Times @@ out}]

Roach`MeijerGReduce[e_, x_Symbol] := Module[{f, ts, rs},
  If[FreeQ[e, x], Return[e]];
  f = e /. UnitStep[1 - x] -> Roach`Ind0[x];
  ts = If[Head[f] === Plus, List @@ f, {f}];
  rs = Roach`mgTerm[#, x] & /@ ts;
  If[!Or @@ rs[[All, 1]],
    (* nothing converted: a bare power of x times a constant is its own
       answer, anything else has no known form *)
    Return[If[And @@ (MatchQ[#, x | Power[x, _?(FreeQ[#, x] &)]] & /@
                Cases[Flatten[{If[Head[#] === Times, List @@ #, #] & /@ ts}], _?(!FreeQ[#, x] &)]),
             e, $Failed]]];
  Total[rs[[All, 2]]] /. Roach`Ind0[x] -> UnitStep[1 - x]]
Roach`MeijerGReduce[___] := $Failed

End[];
$ContextPath = Roach`savedContextPath;
