(* ::Package:: *)

(* ========================================================================== *)
(* Torsion.m -- the order of a divisor class by reduction modulo primes       *)
(*              ([Be] Sec 2.1 DiviOrder / GoodPrime; [T] Ch 6 Sec 2-3).      *)
(*                                                                            *)
(* A prime p is good for the data when p is odd, f reduces to a squarefree     *)
(* polynomial of the same degree (good reduction of the curve), the residue    *)
(* field F has a prime of degree 1 above p unramified over p (a simple root    *)
(* rho of mu mod p: F -> GF(p), t -> rho), and every divisor reduces to a     *)
(* semi-reduced divisor (integral coefficients, A coprime to f mod p, and     *)
(* A | B^2 - f still mod p: the image is a Mumford pair).  Then               *)
(* reduction is a homomorphism of Jacobians, injective on torsion (the prime  *)
(* is unramified and p > 2 = e + 1), so the order of D mod p divides that of  *)
(* D and the quotient is a power of p.  With two good primes p1, p2 and        *)
(* orders o1, o2: if D has order n then n = o1 p1^a = o2 p2^b ([Be] DiviOrder; *)
(* btCombineOrders states the rule, correcting the paper's comparison, which  *)
(* strips the wrong prime from each order).  Only o1 is searched for: n is the *)
(* least o1 p1^a that kills D at p2 (btCandidateOrder), and when none does, D  *)
(* has infinite order.                                                         *)
(*                                                                            *)
(* The order in J(GF(p)) is found by baby-step giant-step with a geometrically *)
(* grown bound, capped by the Weil bound U (Trager's weilBound): O(Sqrt[order]) *)
(* group operations; then made minimal by dividing out primes.                *)
(* ========================================================================== *)

btFieldRho::usage = "btFieldRho[F, p] is the image rho of the generator of the residue field F under a degree-1 prime above p (the least simple root of mu mod p), None over Q, or $Failed when p is not usable for F (a denominator of mu divisible by p, p | disc mu, or no root mod p).";
btFieldRho[F_Association, p_Integer] := Module[{mu, t, lin},
  If[F["Type"] === "Q", Return[None, Module]];
  mu = F["mu"]; t = F["t"];
  If[!denominatorsPrimeToQ[mu, p], Return[$Failed, Module]];
  If[btPC[Discriminant[mu, t], p] === 0, Return[$Failed, Module]];
  lin = Select[First /@ FactorList[btPC[mu, p], Modulus -> p], Exponent[#, t] === 1 &];
  If[lin === {}, Return[$Failed, Module]];
  Min[Mod[-Coefficient[#, t, 0] PowerMod[Coefficient[#, t, 1], -1, p], p] & /@ lin]];

btImage::usage = "btImage[F, e, p, rho] is the image over GF(p) of the polynomial e over F (rho the image of F's generator, None over Q), or $Failed when a coefficient is not p-integral.";
btImage[F_Association, e_, p_Integer, rho_] := Module[{q = kc[F, e]},
  If[rho =!= None, q = Expand[q /. F["t"] -> rho]];
  If[!denominatorsPrimeToQ[q, p], Return[$Failed, Module]];
  btPC[q, p]];

btGoodPrimeData::usage = "btGoodPrimeData[F, f, Es, x, p] is <|\"p\" -> p, \"rho\" -> rho, \"f\" -> f mod p, \"E\" -> {E_i mod p}|> when p is good for the curve y^2 = f and the divisors Es over F, else None.";
btGoodPrimeData[F_Association, f_, Es_List, x_Symbol, p_Integer] := Module[{rho, fp, imgs},
  If[p === 2, Return[None, Module]];
  rho = btFieldRho[F, p];
  If[rho === $Failed, Return[None, Module]];
  fp = btImage[F, f, p, rho];
  If[fp === $Failed || btDeg[fp, x] =!= btDeg[kc[F, f], x], Return[None, Module]];
  (* good reduction: f mod p squarefree of the same degree *)
  If[btPXGCD[fp, D[fp, x], x, p][[1]] =!= 1, Return[None, Module]];
  imgs = {btImage[F, #[[1]], p, rho], btImage[F, #[[2]], p, rho]} & /@ Es;
  If[!FreeQ[imgs, $Failed], Return[None, Module]];
  If[!AllTrue[imgs, btPXGCD[#[[1]], fp, x, p][[1]] === 1 &], Return[None, Module]];
  (* the images must still be Mumford pairs: A | B^2 - f mod p.  p-integral
     coefficients are not enough -- when points of the divisor collide mod p
     with conjugates of others (Q with a repeated root mod p), (B^2 - f)/A has
     p in a denominator, and the pair no longer represents the reduction of the
     divisor (a false certificate on GeneralisedGoursat's klein-007) *)
  If[!AllTrue[imgs, btPRem[#[[2]]^2 - fp, #[[1]], x, p] === 0 &], Return[None, Module]];
  <|"p" -> p, "rho" -> rho, "f" -> fp, "E" -> imgs|>];

btGoodPrimes::usage = "btGoodPrimes[F, f, Es, x, k] is a list of k good primes (btGoodPrimeData records) for y^2 = f and the divisors Es over F, smallest first from btOption[\"FirstPrime\"]. A positive density of primes is good (Chebotarev), so the search ends; btOption[\"MaxPrimeTries\"] only turns a bug into an internal error.";
btGoodPrimes[F_Association, f_, Es_List, x_Symbol, k_Integer] := Module[{p = btOption["FirstPrime"], out = {}, tries = 0, d},
  While[Length[out] < k,
    If[++tries > btOption["MaxPrimeTries"], throwInternal["NoGoodPrimes", <|"f" -> f|>]];
    d = btGoodPrimeData[F, f, Es, x, p];
    If[d =!= None, AppendTo[out, d]];
    p = NextPrime[p]];
  out];

btOrderModP::usage = "btOrderModP[D, f, g, x, p] is the order of the reduced divisor class D over GF(p) on y^2 = f (genus g): baby-step giant-step with a bound grown geometrically (64, 256, ...) up to the Weil bound U = weilBound[p, g] >= #J(GF(p)), so the cost is O(Sqrt[order]) group operations, not O(Sqrt[U]); the multiple found is made minimal by dividing out primes. An internal error past U.";
btOrderModP[D0_, f_, g_Integer, x_Symbol, p_Integer] := Module[
  {dv = btCantorReduce[D0, f, g, x, p], U, B = 64, m, mOld = 0, tbl = <||>, X = {1, 0}, G, Y, n = None},
  If[btCantorZeroQ[dv], Return[1, Module]];
  U = weilBound[p, g];
  tbl[X] = 0;
  While[n === None,
    B = Min[B, U];
    m = Ceiling[Sqrt[B]];
    (* extend the baby steps j D, j < m; the first j with j D = 0 is the order *)
    Do[
      X = btCantorAdd[X, dv, f, g, x, p];
      If[btCantorZeroQ[X], n = j; Break[]];
      If[!KeyExistsQ[tbl, X], tbl[X] = j],
      {j, mOld + 1, m - 1}];
    If[n =!= None, Return[n, Module]];
    mOld = Max[mOld, m - 1];
    (* giant steps i m D, i m <= B + m: a hit gives (i m - j) D = 0 *)
    G = btCantorMultiple[dv, m, f, g, x, p];
    Y = G;
    Do[
      If[KeyExistsQ[tbl, Y], n = i m - tbl[Y]; Break[]];
      Y = btCantorAdd[Y, G, f, g, x, p],
      {i, 1, Ceiling[B/m] + 1}];
    If[n === None,
      If[B >= U, throwInternal["OrderBeyondWeilBound", <|"p" -> p, "D" -> dv|>]];
      B = 4 B]];
  Do[
    While[Mod[n, q] === 0 && btCantorZeroQ[btCantorMultiple[dv, n/q, f, g, x, p]], n = n/q],
    {q, First /@ FactorInteger[n]}];
  n];

btCombineOrders::usage = "btCombineOrders[{p1, o1}, {p2, o2}] is the only possible order of a divisor whose reductions at the good primes p1 != p2 have orders o1, o2: rest p1^v_p1(o2) p2^v_p2(o1), rest the common part of o1 and o2 prime to p1 p2; Infinity when those parts differ (the divisor has infinite order).";
btCombineOrders[{p1_Integer, o1_Integer}, {p2_Integer, o2_Integer}] := Module[{strip, r1, r2},
  strip[n_] := n/(p1^IntegerExponent[n, p1] p2^IntegerExponent[n, p2]);
  r1 = strip[o1]; r2 = strip[o2];
  If[r1 =!= r2, Infinity, r1 p1^IntegerExponent[o2, p1] p2^IntegerExponent[o1, p2]]];

btCandidateOrder::usage = "btCandidateOrder[o1, p1, D2, f2, g, x, p2] is the only possible order of a divisor D whose reduction at the good prime p1 has order o1 and whose reduction at the good prime p2 is D2: o1 p1^a for the least a with (o1 p1^a) D2 = 0, or Infinity when no a <= log_p1 weilBound[p2, g] works. Reduction at an unramified prime p > 2 is injective on torsion, so a torsion D has order o1 p1^a (only its p1-part can die at p1), and (o1 p1^a) D2 = 0 for that a and no smaller one; the p1-part of a torsion order is at most #J(GF(p2)). One order search at p1 and a few multiplications at p2 replace the second search.";
btCandidateOrder[o1_Integer, p1_Integer, D2_, f2_, g_Integer, x_Symbol, p2_Integer] := Module[{A, n = o1},
  A = Floor[Log[p1, weilBound[p2, g]]] + 1;
  Do[
    If[btCantorZeroQ[btCantorMultiple[D2, n, f2, g, x, p2]], Return[n, Module]];
    n = n p1,
    {A + 1}];
  Infinity];

btTorsionOrders::usage = "btTorsionOrders[F, f, Es, x] is the list of the only possible orders of the divisor classes E_i - deg(E_i) P_inf over F: the order at the smallest good prime (btOrderModP) completed by btCandidateOrder at the next one, then screened at btOption[\"ScreenPrimes\"] further good primes, where n E_i must vanish too (reduction is a homomorphism: a torsion divisor of order n is killed by n at every good prime). A candidate refuted there, or no candidate at all, proves infinite order: a non-elementarity certificate is thrown. The screen also keeps a coincidental candidate (a multiple of the order at p2 by chance) away from the characteristic-0 generator, whose cost grows with n.";
btTorsionOrders[F_Association, f_, Es_List, x_Symbol] := Module[{g = btGenus[f, x], gps},
  If[Es === {}, Return[{}, Module]];
  gps = btGoodPrimes[F, f, Es, x, btOption["Primes"] + btOption["ScreenPrimes"]];
  btVerbose[1, "torsion by Cantor arithmetic (Torsion.m): good primes (first two fix the order, the rest screen it)",
    "primes" -> (#["p"] & /@ gps), "Weil bounds" -> (weilBound[#["p"], g] & /@ Take[gps, Min[2, Length[gps]]])];
  btVerbose[2, "the divisors reduced modulo the good primes", "E mod p" -> ({#["p"], #["E"]} & /@ gps)];
  btTorsionOrdersAt[gps, g, x, Length[Es]]];

btTorsionOrdersAt::usage = "btTorsionOrdersAt[gps, g, x, k] is btTorsionOrders from the good-prime records gps (btGoodPrimeData, smallest first) of k divisors, whose \"E\" entries are the reductions: the order at the first prime, completed at the second (btCandidateOrder), screened at the rest; a non-elementarity certificate is thrown for a divisor of infinite order.";
btTorsionOrdersAt[gps_List, g_Integer, x_Symbol, k_Integer] :=
  Table[
    With[{o1 = btOrderModP[gps[[1]]["E"][[i]], gps[[1]]["f"], g, x, gps[[1]]["p"]]},
      With[{n = btCandidateOrder[o1, gps[[1]]["p"], gps[[2]]["E"][[i]], gps[[2]]["f"], g, x, gps[[2]]["p"]]},
        btVerbose[1, "torsion order of E_" <> ToString[i], "order at p1 (p = " <> ToString[gps[[1]]["p"]] <> ")" -> o1,
          "candidate order (killing it at p2 = " <> ToString[gps[[2]]["p"]] <> "; Infinity: none)" -> n];
        If[n === Infinity,
          throwNonElementary["a residue divisor has infinite order in the Jacobian (no multiple o1 p1^a of its order at p1 vanishes at p2)",
            <|"p1" -> gps[[1]]["p"], "o1" -> o1, "p2" -> gps[[2]]["p"]|>]];
        Do[
          If[!btCantorZeroQ[btCantorMultiple[gp["E"][[i]], n, gp["f"], g, x, gp["p"]]],
            throwNonElementary["a residue divisor has infinite order in the Jacobian (its only possible order does not kill it at a further good prime)",
              <|"n" -> n, "p" -> gp["p"]|>]],
          {gp, Drop[gps, 2]}];
        n]],
    {i, k}];

btCombinationOrder::usage = "btCombinationOrder[F, f, Hs, m, x] is the only possible order of the divisor class Sum m_k (H_k - deg(H_k) P_inf) over F (btTorsionOrders; a certificate is thrown for infinite order), computed from the reductions of the H_k alone: reduction modulo a good prime is a homomorphism of Jacobians, so the image of the sum is Sum m_k red(H_k), formed by double-and-add over GF(p) (btCantorMultiple) in O(log |m_k|) group operations.  The sum is never built in characteristic 0, where it is a Mumford pair of degree Sum |m_k| deg H_k: the trace functionals of a degree-10 residue field gave |m_k| ~ 7 10^13 (Gunther corpus 267, 282, 294), and the power H_k^|m_k| of that construction aborted GMP (SIGFPE).";
btCombinationOrder[F_Association, f_, Hs_List, m_List, x_Symbol] := Module[{g = btGenus[f, x], gps},
  gps = btGoodPrimes[F, f, Hs, x, btOption["Primes"] + btOption["ScreenPrimes"]];
  gps = Function[gp, Module[{acc = {1, 0}, p = gp["p"], fp = gp["f"]},
      Do[If[m[[j]] =!= 0,
          acc = btCantorAdd[acc, btCantorMultiple[gp["E"][[j]], m[[j]], fp, g, x, p], fp, g, x, p]],
        {j, Length[m]}];
      Join[gp, <|"E" -> {acc}|>]]] /@ gps;
  btTorsionOrdersAt[gps, g, x, 1]];
