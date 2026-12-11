(* ========================================================================== *)
(* gunther/Pade.m -- residues and the reconstruction of the substitution      *)
(* (paper Sections 4 and 5; gunther.py fibre_radical, realise_fibre,           *)
(* fibre_shape).                                                               *)
(*                                                                            *)
(* A fibre candidate is a list of members {lambda, eps, q}: lambda the value of *)
(* (n p1)^n/(q1'^n r^m) at the poles in the fibre (an element of the field K   *)
(* of the fibre), eps its multiplicity ratio and q (or None) the factor of q1   *)
(* carrying those poles.  realiseFibre[.., N] is Theorem 5.1: one Newton lift   *)
(* of W0 = (n p1/(eps q1'))^mu r^nu (mod q_lambda) to W^n = beta r modulo E =  *)
(* prod q^(N eps), one Chinese remainder step, then the rows of ONE extended   *)
(* Euclidean scheme of (E, W/r_Z) for every admissible set Z of roots of r;    *)
(* a row is accepted by degrees alone (Remark (iv)) and, in characteristic 0,  *)
(* by the residue constant b being one constant on the fibre.                  *)
(* ========================================================================== *)

(* q_lambda = gcd(q1, lambda q1'^n r^m - (n p1)^n), every power taken mod q1 *)
fibreRadical[K_, p1_, q1_, r_, n_, m_, zv_] := Module[{a},
  a = kc[K, zv pMulMod[K, pPowMod[K, pDiff[K, q1], n, q1], pPowMod[K, r, m, q1], q1] -
           pPowMod[K, kc[K, n p1], n, q1]];
  pGCD[K, q1, a]];

bezoutMN[m_, n_] := ExtendedGCD[m, n][[2]];   (* {mu, nu}, mu m + nu n = 1 *)

(* the irreducible factors of r over K (the candidate sets Z) and its        *)
(* squarefree decomposition, memoised per field and radicand                 *)
rFactors[K_, r_] := memo[{"rfactors", K, r}, First /@ pFactorList[K, r]];
rSqf[K_, r_] := memo[{"rsqf", K, r}, pSqfList[K, r][[2]]];

realiseFibre[K_, p1_, q1_, r_, n_, m_, members_, N_Integer] := Module[
  {x = xVar[], dq, z0, eps0, lam0, mu, nu, beta, mods = {}, res = {}, qis = {}, e, qi, a, W, M, Wn1,
   Ecomb, Wc, Mo, d, rfac, rsq, rZ, Wp, r0, t0, r1, t1, A, B, gg, canc, dA, dB, dnum, qq, r2,
   lc, bs, gm, bb, found = None, R = pDeg[r], zdeg},
  dq = pDiff[K, q1];
  {z0, eps0} = members[[1, {1, 2}]];
  lam0 = kc[K, z0 kInv[K, eps0^n]];
  {mu, nu} = bezoutMN[m, n];
  beta = kPow[K, lam0, mu];
  Do[
    {e, qi} = {N mem[[2]], If[mem[[3]] === None, fibreRadical[K, p1, q1, r, n, m, mem[[1]]], mem[[3]]]};
    If[pConstQ[qi], Return[None, Module]];
    a = pMulMod[K, kc[K, n p1], pInvModOrFail[K, kc[K, mem[[2]] dq], qi], qi];
    W = pMulMod[K, pPowMod[K, a, mu, qi], pPowMod[K, r, nu, qi], qi];
    M = kc[K, qi^e];
    stage["newton", Do[Wn1 = pPowMod[K, W, n - 1, M];
       W = pRem[K, kc[K, W - pMulMod[K, kc[K, Wn1 W - beta r], pInvModOrFail[K, kc[K, n Wn1], M], M]], M],
       {BitLength[Max[1, e]] + 1}]];
    If[pRem[K, kc[K, pPowMod[K, W, n, M] - beta r], M] =!= 0, gInternal["Newton lift failed"]];
    AppendTo[mods, M]; AppendTo[res, W]; AppendTo[qis, qi],
    {mem, members}];
  Ecomb = kc[K, Times @@ mods];
  Wc = 0;
  Do[Mo = pQuo[K, Ecomb, mods[[i]]];
     Wc = kc[K, Wc + res[[i]] Mo If[pConstQ[Mo], kInv[K, Mo], pInvModOrFail[K, Mo, mods[[i]]]]],
     {i, Length[mods]}];
  Wc = pRem[K, Wc, Ecomb]; d = pDeg[Ecomb];
  rfac = stage["factor r over K", rFactors[K, r]];
  rsq = stage["sqf r over K", rSqf[K, r]];
  Do[
    rZ = kc[K, Times @@ Zs]; zdeg = pDeg[rZ];
    Wp = If[Zs === {}, Wc, pMulMod[K, Wc, pInvModOrFail[K, rZ, Ecomb], Ecomb]];
    {r0, t0, r1, t1} = {Ecomb, 0, Wp, 1};
    While[r1 =!= 0,
      (* Degree screens, both implied by the acceptance test below, so that  *)
      (* most rows cost no gcd.  With gcd(t1, E) = 1, gcd(r1, t1) divides E   *)
      (* (s1 E + t1 W = r1) and so is 1: the common factor of A = r1 r_Z and   *)
      (* B = t1 divides r_Z, deg B >= deg t1 - |Z| and deg A >= deg r1; and    *)
      (* canc <= R.  (1) dB - canc <= d needs n (deg t1 - |Z|) <= d; deg t1   *)
      (* only grows down the scheme, so the scheme ends there.  (2) dnum -    *)
      (* canc = d with dA != dB needs n deg r1 <= d + R, and dA = dB needs     *)
      (* n deg r1 <= R + n deg t1.                                             *)
      If[n (pDeg[t1] - zdeg) > d, Break[]];
      If[n pDeg[r1] > d + R && n pDeg[r1] > R + n pDeg[t1],
        {qq, r2} = pQR[K, r0, r1];
        {r0, t0, r1, t1} = {r1, t1, r2, kc[K, t0 - qq t1]};
        Continue[]];
      A = kc[K, r1 rZ]; B = t1;
      If[!pConstQ[pGCD[K, t1, Ecomb]],
        {qq, r2} = pQR[K, r0, r1];
        {r0, t0, r1, t1} = {r1, t1, r2, kc[K, t0 - qq t1]};
        Continue[]];
      gg = pGCD[K, A, B];
      If[!pConstQ[gg], A = pQuo[K, A, gg]; B = pQuo[K, B, gg]];
      (* deg of the numerator of A^n/(B^n r) - beta: the only cancellation is *)
      (* r_i^(e_i) at roots of r where A vanishes                             *)
      canc = Total[(#[[2]] pDeg[pGCD[K, A, #[[1]]]]) & /@ rsq];
      dA = n pDeg[A]; dB = R + n pDeg[B];
      dnum = If[dA != dB, Max[dA, dB], pDeg[kc[K, A^n - beta r B^n]]];
      If[dnum - canc == d && dB - canc <= d && pConstQ[pGCD[K, B, Ecomb]],
        lc = kInv[K, pLC[B]]; A = kc[K, A lc]; B = kc[K, B lc];
        If[!charZeroQ[K],
          Return[<|"K" -> K, "A" -> A, "B" -> B, "beta" -> beta, "N" -> N, "d" -> d, "E" -> Ecomb, "Z" -> Zs|>, Module]];
        (* b = n beta p1/(N eps q1' g^m) must be one constant on the fibre *)
        bs = Table[
          gm = pPowMod[K, pMulMod[K, A, pInvModOrFail[K, B, qis[[i]]], qis[[i]]], m, qis[[i]]];
          pMulMod[K, kc[K, n beta p1], pInvModOrFail[K, kc[K, N members[[i, 2]] dq gm], qis[[i]]], qis[[i]]],
          {i, Length[members]}];
        If[AllTrue[bs, pConstQ] && AllTrue[bs, kc[K, # - bs[[1]]] === 0 &],
          Return[<|"K" -> K, "A" -> A, "B" -> B, "beta" -> beta, "b" -> bs[[1]], "lam0" -> lam0,
                   "N" -> N, "d" -> d, "E" -> Ecomb, "Z" -> Zs|>, Module]]];
      {qq, r2} = pQR[K, r0, r1];
      {r0, t0, r1, t1} = {r1, t1, r2, kc[K, t0 - qq t1]}],
    {kz, 0, Length[rfac]}, {Zs, Subsets[rfac, {kz}]}];
  None];

(* c_F (Proposition 6.1) as {num, den} over K:                                *)
(*   c_F = (b/n) g^m t'/(t (t - beta)), g = A/B, t = g^n/r                      *)
(*       = (b/n) A^(m-1) B^(n-m-1) (n A' B r - n A B' r - A B r')/(A^n - beta B^n r). *)
fibreCF[K_, F_, r_, n_, m_] := Module[{A = F["A"], B = F["B"], b = F["b"], beta = F["beta"], num, den, g},
  num = kc[K, (b/n) A^(m - 1) B^(n - m - 1) (n pDiff[K, A] B r - n A pDiff[K, B] r - A B pDiff[K, r])];
  den = kc[K, A^n - beta B^n r];
  g = pGCD[K, num, den];
  If[!pConstQ[g], num = pQuo[K, num, g]; den = pQuo[K, den, g]];
  {num, den}];
