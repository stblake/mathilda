(* ========================================================================== *)
(* gunther/Order.m -- the integer N (paper Section 6; gunther.py make_reducer, *)
(* order_mod_p, candidate_N).                                                  *)
(*                                                                            *)
(* n >= 3: Theorem 6.1 (Riemann-Hurwitz) bounds N d0 <= (2g - 2 + n s)/(n - 2): *)
(* a finite list, no arithmetic, the verdict certified.                         *)
(* n = 2:  Theorem 6.2, N is a multiple of the order N0 of [D - sigma D], and   *)
(* Proposition 6.3 reads N0 off the least N_p realised over GF(p) at a good    *)
(* prime.  Two good primes with N_p = N_p' give the single candidate N_p; two  *)
(* different orders prove the class is not torsion (no candidate).  Over       *)
(* Q(params) the parameters are specialised to elements of GF(p) (generic       *)
(* verdict, Section 6 "Parameters"); a number field K0 = Q(theta) sends theta  *)
(* to a root of its minimal polynomial mod p (a prime of degree one).          *)
(* The realisation over GF(p) is realiseFibre itself, on fFF[p] (FLINT nmod).  *)
(* ========================================================================== *)

(* a ring map K0 -> GF(p): a substitution rule list, or None (not good) *)
reducerSubs[K0_, p_, seed_] := Module[{ps, mu, t, rts},
  Switch[kind[K0],
    "Q", {},
    "P", ps = K0["params"];
         Table[ps[[i]] -> Mod[5 (i - 1) + 3 seed + 1, p - 1] + 1, {i, Length[ps]}],
    "NF", t = K0["t"]; mu = K0["mu"];
         If[!ffSquarefreeQ[mu, t, p], Return[None, Module]];
         rts = ffRoots[mu, t, p];
         If[rts === {}, None, {t -> rts[[Mod[seed, Length[rts]] + 1]]}],
    _, None]];

ffRoots[a_, t_, p_] := With[{ar = ffReduce[p, a]},
  Sort[Mod[-Coefficient[#, t, 0] PowerMod[Coefficient[#, t, 1], -1, p], p] & /@
    Select[First /@ FactorList[ar, Modulus -> p], Exponent[#, t] == 1 &]]];
ffSquarefreeQ[a_, t_, p_] := Block[{$gx = t},
  With[{K = fFF[p], ar = ffReduce[p, a]}, pDeg[ar] == Exponent[a, t] && pSquarefreeQ[K, ar]]];

(* the reduction of a polynomial over K0 (Throw on a denominator divisible by p) *)
redPoly[subs_, p_, e_] := ffReduce[p, Together[e /. subs]];

(* The fibre reduced at p: {GF(p), p1, q1, r, members} over GF(p), or None     *)
(* when p is not a good prime (Proposition 6.3's conditions).                   *)
reduceFibreModP[K0_, K_, p1_, q1_, r_, n_, m_, members_, minpoly_, p_, seed_] := Module[
  {subs, Fp = fFF[p], P1, Q1, Rr, radr, radp, sq, mem, rts},
  subs = Catch[reducerSubs[K0, p, seed], "GuntherBadPrime", None &];
  If[subs === None, Return[None, Module]];
  Catch[
    P1 = redPoly[subs, p, p1]; Q1 = redPoly[subs, p, q1]; Rr = redPoly[subs, p, r];
    radr = kc[K0, Times @@ (First /@ rSqf[K0, r])];
    radp = redPoly[subs, p, radr];
    If[P1 === 0 || pDeg[Q1] != pDeg[q1] || pDeg[Rr] != pDeg[r], Throw[None, "GuntherBadPrime"]];
    sq = kc[Fp, Q1 radp];
    If[pDeg[sq] != pDeg[q1] + pDeg[radr] || !pSquarefreeQ[Fp, sq], Throw[None, "GuntherBadPrime"]];
    If[K === K0,
      mem = {redScalar[subs, p, #[[1]]], #[[2]], If[#[[3]] === None, None, redPoly[subs, p, #[[3]]]]} & /@ members,
      (* a residue field Q(z): z to a root of its minimal polynomial mod p *)
      If[AnyTrue[members, #[[3]] =!= None &], Throw[None, "GuntherBadPrime"]];
      If[!ffSquarefreeQ[minpoly, K["t"], p], Throw[None, "GuntherBadPrime"]];
      rts = DeleteCases[ffRoots[minpoly, K["t"], p], 0];
      If[rts === {}, Throw[None, "GuntherBadPrime"]];
      mem = {{First[rts], 1, None}}];
    If[AnyTrue[mem, #[[1]] === 0 || Mod[#[[2]], p] == 0 &], Throw[None, "GuntherBadPrime"]];
    {Fp, P1, Q1, Rr, mem},
    "GuntherBadPrime", None &]];

realisedModPQ[red_, n_, m_, Nn_] := Catch[
  realiseFibre[red[[1]], red[[2]], red[[3]], red[[4]], n, m, red[[5]], Nn] =!= None,
  "GuntherNoInverse", False &];

(* least N with the fibre realised over GF(p), or None *)
orderModP[K0_, K_, p1_, q1_, r_, n_, m_, members_, minpoly_, p_, seed_] := Module[{red, cap},
  red = reduceFibreModP[K0, K, p1, q1, r, n, m, members, minpoly, p, seed];
  If[red === None, Return[None, Module]];
  cap = Floor[(1 + Sqrt[N[p]])^(genus2m2[K0, r, n] + 2)] + 1;
  Do[If[realisedModPQ[red, n, m, Nn], Return[Nn, Module]], {Nn, 1, cap}];
  None];

(* ---- the modular screen (a deviation from the reference) ---------------- *)
(* A realisation over K reduces to one over GF(p) at all but finitely many    *)
(* primes of degree one (A, B and the leading terms of the degree test are     *)
(* p-integral and non-zero there).  So before the realisation of N over a      *)
(* residue field of degree >= screenMinDegree[] (where one Newton lift and one *)
(* Euclidean scheme cost seconds: Section 9, Finding (iv)), N is tried at      *)
(* screenPrimes[] good primes > screenMinPrime[]; it is skipped when none of   *)
(* them realises it.  The screen only skips work: an answer is still found    *)
(* and verified over K, and a skip can at worst lose an answer (a decline),    *)
(* never produce one; the verdict of such a run is marked uncertified.         *)
screenQ[] := True;
screenMinDegree[] := 3;
screenMinPrime[] := 101;
screenPrimes[] := 2;

(* {True | False | None}: realised at some screening prime, at none, or no good prime found *)
screenRealisedQ[K0_, K_, p1_, q1_, r_, n_, m_, members_, minpoly_, Nn_] := Module[{p = screenMinPrime[], k = 0, used = 0, red},
  While[used < screenPrimes[] && p < 20000,
    p = NextPrime[p]; k++;
    red = reduceFibreModP[K0, K, p1, q1, r, n, m, members, minpoly, p, k];
    If[red === None, Continue[]];
    used++;
    If[realisedModPQ[red, n, m, Nn], Return[True, Module]]];
  If[used < screenPrimes[], None, False]];

redScalar[subs_, p_, c_] := ffReduce[p, Together[c /. subs]];

(* {list of N to try over K, certified?} *)
candidateN[K0_, K_, p1_, q1_, r_, n_, m_, members_, minpoly_, Nmax_] := Module[
  {s = 0, d0 = 0, dqz, reds, caps, ords, found, L, p = 3, k = 0, o},
  If[n >= 3,
    Do[dqz = Which[
         mem[[3]] =!= None, pDeg[mem[[3]]],
         KeyExistsQ[$gMemo, {"qzdeg", qzKey[K0, minpoly, mem[[1]]]}], $gMemo[{"qzdeg", qzKey[K0, minpoly, mem[[1]]]}],
         True, pDeg[fibreRadical[K, p1, q1, r, n, m, mem[[1]]]]];
       s += dqz; d0 += mem[[2]] dqz, {mem, members}];
    If[d0 == 0, Return[{{}, True}, Module]];
    Return[{Range[1, Quotient[genus2m2[K0, r, n] + n s, (n - 2) d0]], True}, Module]];
  (* n = 2.  The reference computes N_p at one good prime and then at a      *)
  (* second, each by trying N = 1, 2, ... up to the Weil bound (~p^genus: its  *)
  (* time-outs on non-torsion classes).  Here the two good primes are searched *)
  (* together, N by N, up to orderSearchMax[], so a pair of large orders costs *)
  (* a bounded search.                                                         *)
  (* Proposition 6.3 says N_p = N0 at every good prime when [D - sigma D] has  *)
  (* order N0.  That is too strong: for (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])    *)
  (* (N0 = 2, g = 2 x, beta = -2) the reference's own order_mod_p gives N_p = 2 *)
  (* at p = 3, 5, 11, 13 but N_p = 1 at p = 7 and 17.  What does hold is that  *)
  (* reduction is a homomorphism, so N_p divides N0.  So the candidates are the *)
  (* multiples of L = lcm(N_p, N_p') up to max(L, Nmax), L first: the paper's    *)
  (* single candidate when the two orders agree (the verdict then carries its   *)
  (* certificate), the multiples as a safety net; when they differ the class   *)
  (* may still be torsion, so the verdict is not certified.                    *)
  reds = {};
  While[Length[reds] < orderPrimes[] && p < 200,
    o = reduceFibreModP[K0, K, p1, q1, r, n, m, members, minpoly, p, k];
    If[o =!= None, AppendTo[reds, o]];
    p = NextPrime[p]; k++];
  If[Length[reds] < 2, Return[{Range[1, Nmax], False}, Module]];
  caps = Min[Floor[(1 + Sqrt[N[#[[1]]["p"]]])^(genus2m2[K0, r, n] + 2)] + 1, orderSearchMax[]] & /@ reds;
  ords = ConstantArray[None, Length[reds]];
  Do[Do[If[ords[[i]] === None && Nn <= caps[[i]] && realisedModPQ[reds[[i]], n, m, Nn], ords[[i]] = Nn],
        {i, Length[reds]}];
     If[FreeQ[ords, None], Break[]],
     {Nn, 1, Max[caps]}];
  found = DeleteCases[ords, None];
  If[found === {}, Return[{{}, False}, Module]];
  L = LCM @@ found;
  (* orders that do not divide one another: one of the two primes would have to *)
  (* be degenerate in BOTH directions -- the class is taken to be non-torsion,  *)
  (* as the paper does, but without a certificate.  A realisation at a large L  *)
  (* (degree L d0 over K) is never attempted.                                   *)
  If[!MemberQ[found, L] || L > orderSearchMax[], Return[{{}, False}, Module]];
  {Range[L, Max[L, Nmax], L], Length[found] == Length[ords] && Equal @@ found}];

orderPrimes[] := 2;
(* the largest N searched modulo p: a non-torsion class has a large order mod *)
(* p (up to the Weil bound, ~p^genus), and each N costs one reconstruction per *)
(* candidate set Z at every prime                                             *)
orderSearchMax[] := 48;

(* the residue factor a whose roots are the lambda of a member: its own       *)
(* minimal polynomial over a residue field, gz - lambda over K0               *)
qzKey[K0_, minpoly_, zv_] := If[minpoly =!= None, minpoly, kc[K0, gz - zv]];
