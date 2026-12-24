(* ========================================================================== *)
(* gunther/Order.m -- the integer N (paper Section 6; gunther.py make_reducer, *)
(* order_mod_p, candidate_N).                                                  *)
(*                                                                            *)
(* n >= 3: Theorem 6.1 (Riemann-Hurwitz) bounds N d0 <= (2g - 2 + n s)/(n - 2): *)
(* a finite list, no arithmetic, the verdict certified.                         *)
(* n = 2:  Theorem 6.2, the N realisable over Qbar are the multiples of the   *)
(* order T of [D - sigma D]; over the fibre's field k the least one, N_k, is T *)
(* or 2T (Lemma 6.3 of the corrected paper: a quadratic obstruction).  At a   *)
(* good prime N_p is in {T, 2T} up to a power of p (Proposition 6.5), so the   *)
(* N_p at two or three good primes give L = lcm(N_p) and the candidates L, 2L *)
(* (Corollary 6.6), and their valuations certify a non-torsion class.  Over    *)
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
    gVerbose[1, "N by the Riemann-Hurwitz bound (n >= 3)", "n" -> n];
    Do[dqz = Which[
         mem[[3]] =!= None, pDeg[mem[[3]]],
         KeyExistsQ[$gMemo, {"qzdeg", qzKey[K0, minpoly, mem[[1]]]}], $gMemo[{"qzdeg", qzKey[K0, minpoly, mem[[1]]]}],
         True, pDeg[fibreRadical[K, p1, q1, r, n, m, mem[[1]]]]];
       s += dqz; d0 += mem[[2]] dqz, {mem, members}];
    If[d0 == 0, Return[{{}, True}, Module]];
    gVerbose[1, "Riemann-Hurwitz: N <= (2 g - 2 + n s)/((n - 2) d0)", "2g - 2" -> genus2m2[K0, r, n], "s" -> s, "d0" -> d0,
      "bound" -> Quotient[genus2m2[K0, r, n] + n s, (n - 2) d0]];
    Return[{Range[1, Quotient[genus2m2[K0, r, n] + n s, (n - 2) d0]], True}, Module]];
  (* n = 2.  The reference computes N_p at one good prime and then at a      *)
  (* second, each by trying N = 1, 2, ... up to the Weil bound (~p^genus: its  *)
  (* time-outs on non-torsion classes).  Here up to orderPrimes[] good primes  *)
  (* are searched together, N by N, each up to the bound 2 (1 + Sqrt[p])^(2 g) *)
  (* of the corrected Proposition 6.5(a), capped at orderSearchMax[], so large *)
  (* orders cost a bounded search.                                             *)
  (* What holds (corrected paper: Lemma 6.3, Proposition 6.5, Corollary 6.6):  *)
  (* with T the order of [D - sigma D], N_p = 2^delta_p T/p^a_p, delta_p in    *)
  (* {0, 1} -- the factor 2 is a quadratic obstruction (the pair {g,           *)
  (* beta r/g} realising T may be conjugate over the field, Lemma 6.3), not a  *)
  (* drop in the class's order -- and the least N realisable over k is L or 2L, *)
  (* L = lcm(N_p).  So the candidates always include L and 2L; and the        *)
  (* valuation test of Corollary 6.6 (odd l: v_l(N_p) equal over p != l,       *)
  (* v_l(N_l) not above them; v_2(N_p) within one of each other) certifies a   *)
  (* class as non-torsion when it fails.  The verdict is certified when the    *)
  (* test passes on at least two primes and both L and 2L are tried.          *)
  reds = {};
  While[Length[reds] < orderPrimes[] && p < 200,
    o = reduceFibreModP[K0, K, p1, q1, r, n, m, members, minpoly, p, k];
    If[o =!= None, AppendTo[reds, o]];
    p = NextPrime[p]; k++];
  If[Length[reds] < 2, Return[{Range[1, Nmax], False}, Module]];
  caps = Min[2 Floor[(1 + Sqrt[N[#[[1]]["p"]]])^(genus2m2[K0, r, n] + 2)] + 1, orderSearchMax[]] & /@ reds;
  ords = ConstantArray[None, Length[reds]];
  Do[Do[If[ords[[i]] === None && Nn <= caps[[i]] && realisedModPQ[reds[[i]], n, m, Nn], ords[[i]] = Nn],
        {i, Length[reds]}];
     If[FreeQ[ords, None], Break[]],
     {Nn, 1, Max[caps]}];
  found = Select[Transpose[{#[[1]]["p"] & /@ reds, ords}], #[[2]] =!= None &];   (* {p, N_p} *)
  $gOrders = Transpose[{#[[1]]["p"] & /@ reds, ords}];   (* for GuntherReduce's "OrdersModP" *)
  gVerbose[1, "orders modulo good primes (n = 2)", "good primes" -> (#[[1]]["p"] & /@ reds), "search caps" -> caps,
    "N_p" -> ords];
  If[Length[found] >= 2,
    gVerbose[1, "Corollary 6.6 valuation test", "{p, N_p}" -> found, "torsion compatible" -> torsionCompatibleQ[found]]];
  If[found === {}, Return[{{}, False}, Module]];
  If[Length[found] >= 2 && !torsionCompatibleQ[found], Return[{{}, True}, Module]];
  L = LCM @@ found[[All, 2]];
  (* a realisation at a large L (degree L d0 over K) is never attempted *)
  If[L > orderSearchMax[], Return[{{}, False}, Module]];
  {Range[L, Max[2 L, Nmax], L], Length[found] >= 2}];

(* Corollary 6.6 (i)-(ii) on {{p, N_p}, ...}, at least two good primes: False  *)
(* proves that the class is not torsion.                                     *)
torsionCompatibleQ[found_] := Module[{ns = found[[All, 2]], ls, v2},
  ls = Select[Union @@ (First /@ FactorInteger[#] & /@ ns), OddQ[#] && # > 1 &];
  v2 = IntegerExponent[#, 2] & /@ ns;
  Max[v2] - Min[v2] <= 1 &&
  AllTrue[ls, Function[l, Module[{others, own},
    others = IntegerExponent[#[[2]], l] & /@ Select[found, #[[1]] != l &];
    own = IntegerExponent[#[[2]], l] & /@ Select[found, #[[1]] == l &];
    others =!= {} && Equal @@ others && AllTrue[own, # <= First[others] &]]]]];

orderPrimes[] := 3;
(* the largest N searched modulo p: a non-torsion class has a large order mod *)
(* p (up to the Weil bound, ~p^genus), and each N costs one reconstruction per *)
(* candidate set Z at every prime                                             *)
orderSearchMax[] := 48;

(* the residue factor a whose roots are the lambda of a member: its own       *)
(* minimal polynomial over a residue field, gz - lambda over K0               *)
qzKey[K0_, minpoly_, zv_] := If[minpoly =!= None, minpoly, kc[K0, gz - zv]];
