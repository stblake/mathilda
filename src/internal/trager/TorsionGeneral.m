(* ::Package:: *)

(* ========================================================================== *)
(* TorsionGeneral.m -- the torsion decision on a GENERAL curve (Trager plan   *)
(*                     P7b): is some multiple N delta of a residue divisor    *)
(*                     principal?  [T] Ch 6 Sec 2-3, with the class group of  *)
(*                     the reduced curve from its zeta function.              *)
(*                                                                            *)
(* Reduction.  At a prime p of good reduction the divisor class group maps    *)
(* homomorphically to Jac(C_p)(GF(p)), injectively on classes of order prime  *)
(* to p ([T] Theorem p.67).  So with two good primes p < q and o_p, o_q the   *)
(* orders of the reduced class: if the prime-to-pq parts of o_p and o_q       *)
(* differ, delta has infinite order (NonElementary); otherwise the only        *)
(* possible order is N = n0 p^v_p(o_q) q^v_q(o_p), and one exact principality *)
(* test of N delta over Q decides (TorsionModP.m, the radical analogue).     *)
(*                                                                            *)
(* Good prime (Trager pp.66-69; Schultz 2015 Sec 4.2 p.11, after Poteaux and *)
(* Rybowicz, JSC 47(1), 2012; docs/notes/SCHULTZ_2015_NOTES.md): p > n; the  *)
(* coefficients of the remainder and the residue data have denominators prime *)
(* to p; the residue polynomial stays squarefree with no zero root; the      *)
(* residue field has a prime of degree 1 over p (rho); the reduced curve has  *)
(* the SAME genus and stays absolutely irreducible (its GF(p) record,         *)
(* IntegralBasis Modulus -> p); every reduced residue divisor has the degree  *)
(* of its characteristic-0 counterpart.                                       *)
(*                                                                            *)
(* Frame mod p.  The curve g(z, Y) of the general record is re-shifted over   *)
(* GF(p): z = b + 1/u with g(b, Y) irreducible of degree n mod p, so that     *)
(* u = infinity is ONE inert place P of degree n, where the record's basis is *)
(* normal and ord_P is read off degrees (Jacobian.m, placeOrder for general   *)
(* records).  Every degree-0 class is then [A - s P] with A >= 0 finite of    *)
(* degree s n (Hess 2002 Def 8.1 with the reduction divisor P), zero iff s =  *)
(* 0: jacReduce / jacAdd / jacMultiple of Jacobian.m run unchanged.  P has    *)
(* degree n > 1 in general, so the reduced form is not unique (no BSGS keys); *)
(* the order comes from the class number instead.                             *)
(*                                                                            *)
(* Class number.  h = #Jac(C_p)(GF(p)) = L(1), L the numerator of the zeta    *)
(* function, from the counts N_1..N_g of places of degree 1 over GF(p^k)      *)
(* (c["PlaceCounts", g, Modulus -> p], src/alg_curves/ac_zeta.c) by Newton's  *)
(* identities.  The order of a class divides h: strip each prime of h while   *)
(* the class stays annihilated -- O(log h) class operations, no search.       *)
(* ========================================================================== *)

generalClassNumber::usage = "generalClassNumber[g, y, z, p, genus] is the order of the degree-0 divisor class group of the curve g(z, y) = 0 reduced mod p, h = L(1) with L the L-polynomial of its zeta function (from the place counts over GF(p^k), k <= genus), or None when the counts are not available. Hasse-Weil bounds are asserted.";
generalClassNumber[g_, y_Symbol, z_Symbol, p_Integer, genus_Integer] := generalClassNumber[g, y, z, p, genus, 1];
generalClassNumber::usage = generalClassNumber::usage <> " generalClassNumber[g, y, z, p, genus, f] is the order of the group over GF(p^f), from the same L-polynomial: #Jac(C_p)(GF(p^f)) = Prod_i (1 - alpha_i^f) = Res_T(T^f - 1, L(T)) for L(T) = Prod_i (1 - alpha_i T) (generalLPolynomial).";
generalClassNumber[g_, y_Symbol, z_Symbol, p_Integer, genus_Integer, f_Integer] := Module[{a, h, T},
  If[genus === 0, Return[1, Module]];
  a = generalLPolynomial[g, y, z, p, genus];
  If[a === None, Return[None, Module]];
  (* the roots of T^f - 1 are the f-th roots of unity z, and
     Prod_z L(z) = Prod_i Prod_z (1 - alpha_i z) = Prod_i (1 - alpha_i^f) *)
  h = If[f === 1, Total[a], Resultant[T^f - 1, a . T^Range[0, 2 genus], T]];
  If[!IntegerQ[h] || !((Sqrt[p^f] - 1)^(2 genus) <= h <= (Sqrt[p^f] + 1)^(2 genus)),
    throwInternal["generalClassNumberHasseWeil", <|"p" -> p, "f" -> f, "h" -> h, "L" -> a|>]];
  h];

generalLPolynomial::usage = "generalLPolynomial[g, y, z, p, genus] is the coefficient list {a_0 = 1, a_1, ..., a_(2 genus)} of the L-polynomial L(T) = Prod_i (1 - alpha_i T) of the curve g(z, y) = 0 reduced mod p (the numerator of its zeta function), from the counts N_1..N_genus of places of degree 1 over GF(p^k) (c[\"PlaceCounts\", genus, Modulus -> p], src/alg_curves/ac_zeta.c) by Newton's identities and the functional equation a_(2g-k) = p^(g-k) a_k; None when the counts are not available (p^genus > 4*10^7, or the counting declined).";
generalLPolynomial[g0_, y_Symbol, z_Symbol, p_Integer, genus_Integer] := Module[{Nk, s, a, g = gfMod[g0, p], gm},
  (* a hyperelliptic or superelliptic curve above the place-count range:
     Kedlaya's algorithm (Gaudry-Guerel for y^m)
     (c["LPolynomial", Modulus -> p], src/alg_curves/ac_kedlaya.c), polynomial
     in the genus and linear in p.  Its own checks (p-integrality, the
     functional equation, Weil, N_1 against a count) gate the answer; the
     caller asserts Lagrange (h cl = 0) before reading an order off h, and the
     order it reads is exact for any multiple h of it.  A length other than
     2 genus + 1 is a reduction of lower genus: a bad prime, None *)
  If[generalKedlayaQ[g, y, p, genus],
    (* "Automatic" takes every curve Kedlaya's kernels decline (a general
       plane curve, a binomial with an exponent not prime to m) to
       Tuitman's algorithm (src/alg_curves/ac_tuitman.c) *)
    a = Quiet[AlgebraicCurve[g, {z, y}]["LPolynomial", Modulus -> p,
      If[TrueQ[tragerOption["KedlayaMixed"]] || !kedlayaCurveQ[g, y], "Automatic", "Squarefree"]]];
    If[VectorQ[a, IntegerQ] && Length[a] === 2 genus + 1, Return[a, Module]];
    (* the lift g of the reduction is a curve over Q of its own, whose exact
       data Tuitman's algorithm reads: it can fail the hypotheses at a prime
       of good reduction (a lift of a singular model need not keep its
       singularities).  A curve over Q has one model for every prime, the
       rational model (generalClassNumberCurve), on which Theorem T of
       TRAGER_PLAN.md guarantees an answer outside c["TuitmanBadPrimes"]; the
       L-polynomial is that of the reduction either way *)
    gm = generalClassNumberCurve[g0, y, z, p];
    If[gm =!= None && gm =!= g && TrueQ[tragerOption["KedlayaMixed"]],
      a = Quiet[AlgebraicCurve[gm, {z, y}]["LPolynomial", Modulus -> p, "Automatic"]];
      If[VectorQ[a, IntegerQ] && Length[a] === 2 genus + 1, Return[a, Module]]];
    (* a curve with algebraic constants has no model over Q to which Theorem T
       applies: when theta is special in its family every lift has a larger
       genus and fails at every prime (y^3 + y^2 + (x^2 - 2)(x - Sqrt[2])
       (x^12 + 1), 864 s, "incomplete").  Tuitman's algorithm on the record
       over K itself, at the degree-1 prime gfMod uses (TuitmanK.m, Theorem T'
       of TRAGER_PLAN.md) *)
    If[gm === None && TrueQ[tragerOption["TuitmanOverK"]] && !kedlayaCurveQ[g, y],
      a = Quiet[tuitmanKLPolynomial[g0, y, z, p, genus]];
      If[VectorQ[a, IntegerQ] && Length[a] === 2 genus + 1, tragerNoteRoute["TuitmanOverK"]; Return[a, Module]]];
    Return[None, Module]];
  If[p^genus > 4*10^7, Return[None, Module]];
  Nk = Quiet[AlgebraicCurve[g, {z, y}]["PlaceCounts", genus, Modulus -> p]];
  If[!VectorQ[Nk, IntegerQ], Return[None, Module]];
  (* log L(T) = Sum_k (N_k - 1 - p^k) T^k / k; a_(2g-k) = p^(g-k) a_k *)
  s = Table[Nk[[k]] - 1 - p^k, {k, genus}];
  a = ConstantArray[0, 2 genus + 1]; a[[1]] = 1;
  Do[a[[k + 1]] = Sum[s[[i]] a[[k - i + 1]], {i, 1, k}]/k, {k, 1, genus}];
  Do[a[[genus + i + 1]] = p^i a[[genus - i + 1]], {i, 1, genus}];
  If[!AllTrue[a, IntegerQ], throwInternal["generalClassNumberNonIntegral", <|"p" -> p, "N" -> Nk|>]];
  a];

generalKedlayaQ::usage = "generalKedlayaQ[g, y, p, genus] is True when the L-polynomial of the curve g(z, y) = 0 mod p is taken from p-adic cohomology (c[\"LPolynomial\"]): tragerOption[\"KedlayaLPolynomial\"] is True, the curve has degree 2 in y or is a binomial in y (kedlayaCurveQ: Kedlaya, Gaudry-Guerel) or tuitmanCurveQ holds (any other plane curve: Tuitman), p is odd and prime to the degree in y and p^genus exceeds tragerOption[\"KedlayaAbove\"] (by default the place-count range 4*10^7, where the counts are the reference and keep their speed).";
generalKedlayaQ[g_, y_Symbol, p_Integer, genus_Integer] :=
  TrueQ[tragerOption["KedlayaLPolynomial"]] && (kedlayaCurveQ[g, y] || tuitmanCurveQ[g, y, p]) && OddQ[p] && p > 2 &&
    Mod[Exponent[g, y], p] =!= 0 && p^genus > tragerOption["KedlayaAbove"];

tragerOption["TuitmanLPolynomial"] = True;
tuitmanCurveQ::usage = "tuitmanCurveQ[g, y, p] is True when c[\"LPolynomial\", Modulus -> p] may take the curve g = 0 to Tuitman's algorithm (src/alg_curves/ac_tuitman.c): tragerOption[\"TuitmanLPolynomial\"] is True (default; False: only the shapes of kedlayaCurveQ, as before) and p exceeds the degree in y. Every plane curve qualifies by its shape; the kernel itself declines a prime where its hypotheses fail (branch points colliding mod p, no unramified fibre over GF(p), ...), and then generalGoodPrimesScan passes to the next prime.";
tuitmanCurveQ[g_, y_Symbol, p_Integer] :=
  TrueQ[tragerOption["TuitmanLPolynomial"]] && With[{m = Exponent[g, y]}, IntegerQ[m] && p > m];

kedlayaCurveQ::usage = "kedlayaCurveQ[g, y] is True when c[\"LPolynomial\"] applies to the curve g = 0 (by its shape): degree 2 in y (hyperelliptic), or a binomial a_m y^m + a_0 (superelliptic, Gaudry-Guerel).";
kedlayaCurveQ[g_, y_Symbol] := With[{m = Exponent[g, y]},
  m === 2 || (IntegerQ[m] && m >= 3 && AllTrue[Range[1, m - 1], Coefficient[g, y, #] === 0 &])];

generalKedlayaRecordQ::usage = "generalKedlayaRecordQ[ctx, p] is True when the first prime of a pair may lie above the place-count range for the record of ctx: its class number then comes from p-adic cohomology (generalKedlayaQ): Kedlaya's algorithm on a record of degree 2 in y or a binomial in y (kedlayaCurveQ), Tuitman's on any other (tuitmanCurveQ), p odd and prime to m.";
generalKedlayaRecordQ[ctx_Association, p_Integer] :=
  TrueQ[tragerOption["KedlayaLPolynomial"]] && OddQ[p] && Mod[ctx["B"]["m"], p] =!= 0 &&
    (kedlayaCurveQ[ctx["B"]["g"], ctx["B"]["y"]] || tuitmanCurveQ[ctx["B"]["g"], ctx["B"]["y"], p]);

residueRhoModP::usage = "residueRhoModP[K, p] is the image rho in GF(p) of the generator of the residue field K at a prime of degree 1 over p (Null over Q), or None when K has no such prime (or p divides the discriminant of its minimal polynomial). The choice is compatible with the images gfMod gives the literal I and radical constants, as goodPrime requires.";
residueRhoModP[K_Association, p_Integer] := Module[{lin, rhos},
  If[K["Type"] =!= "NF", Return[Null, Module]];
  If[!denominatorsPrimeToQ[K["mu"], p] || !nonzeroModQ[Discriminant[K["mu"], K["t"]], p], Return[None, Module]];
  lin = Select[FactorList[gfMod[K["mu"], p], Modulus -> p], Exponent[#[[1]], K["t"]] === 1 &];
  If[lin === {}, Return[None, Module]];
  rhos = gfMod[-Coefficient[#[[1]], K["t"], 0] PowerMod[Coefficient[#[[1]], K["t"], 1], -1, p], p] & /@ lin;
  If[KeyExistsQ[K, "I"], rhos = Select[rhos, gfMod[K["I"] /. K["t"] -> #, p] === gfImageI[p] &]];
  If[KeyExistsQ[K, "consts"],
    rhos = Select[rhos, Function[r0, AllTrue[K["consts"],
      gfMod[#[[2]] /. K["t"] -> r0, p] === gfConstImage[#[[1]], p] &]]]];
  If[rhos === {}, None, First[rhos]]];

generalResidueDegreeForce::usage = "generalResidueDegreeForce (default None) is a test hook: an integer f > 1 makes residuePrimeModP embed the residue field GF(p) of a degree-1 prime into GF(p^f), so that the order of a class over GF(p) can be compared with its order over GF(p^f) (equal: J(GF(p)) -> J(GF(p^f)) is injective).";
generalResidueDegreeForce = None;

residuePrimeModP::usage = "residuePrimeModP[K, p] is the prime of the residue field K at which its data are reduced mod p: <|\"F\" -> the residue field of that prime, \"rho\" -> the image of K's generator|>. A prime of degree 1 when K has one (residueRhoModP: F = GF(p), as before); otherwise, with tragerOption[\"ResidueExtension\"], a prime of the least degree f <= tragerOption[\"ResidueExtensionMaxDegree\"] over p, F = GF(p^f) = GF(p)[s]/(phi(s)) for the factor phi of mu mod p and rho = s (a residue field carrying I or radical constants: a prime above the degree-1 prime of the constant field that reduces the curve data, gfConstRoot and gfImageI). None when p is not usable.";
residuePrimeModP[K_Association, p_Integer] := Module[{rho = residueRhoModP[K, p], fl, phi, s},
  (* the test hook: the same prime, its residue field embedded in GF(p^f) *)
  If[rho =!= None && IntegerQ[generalResidueDegreeForce] && generalResidueDegreeForce > 1,
    s = Unique["Trager`Private`gfs"];
    phi = SelectFirst[Flatten[Table[s^generalResidueDegreeForce + a s + b, {a, 0, p - 1}, {b, 1, p - 1}]],
      Length[Select[FactorList[#, Modulus -> p], !FreeQ[#[[1]], s] &]] === 1 &&
        Exponent[First[Select[FactorList[#, Modulus -> p], !FreeQ[#[[1]], s] &]][[1]], s] === generalResidueDegreeForce &, None];
    If[phi =!= None, Return[<|"F" -> fieldGFq[p, s, phi], "rho" -> rho|>, Module]]];
  If[rho =!= None, Return[<|"F" -> fieldGF[p], "rho" -> rho|>, Module]];
  If[!TrueQ[tragerOption["ResidueExtension"]] || !TrueQ[generalResidueExtensionAllowed] || K["Type"] =!= "NF",
    Return[None, Module]];
  If[!denominatorsPrimeToQ[K["mu"], p] || !nonzeroModQ[Discriminant[K["mu"], K["t"]], p], Return[None, Module]];
  fl = SortBy[Select[FactorList[gfMod[K["mu"], p], Modulus -> p], !FreeQ[#[[1]], K["t"]] &], Exponent[#[[1]], K["t"]] &];
  (* a residue field carrying constants (radicals, I) must be reduced by the
     same homomorphism as the curve's data, which are reduced at the degree-1
     prime of the constant field fixed by gfConstRoot and gfImageI: the prime
     of K is one above it -- a factor phi of mu at whose root every constant's
     representation takes that constant's image (what residueRhoModP asks of
     a root of degree 1) *)
  fl = Select[fl, Function[fac, Module[{phi0 = fac[[1]], t = K["t"]},
    (!KeyExistsQ[K, "I"] || gfModQ[PolynomialRemainder[gfMod[K["I"], p] - gfImageI[p], phi0, t, Modulus -> p], p] === 0) &&
    (!KeyExistsQ[K, "consts"] || AllTrue[K["consts"],
      gfModQ[PolynomialRemainder[gfMod[#[[2]], p] - gfConstImage[#[[1]], p], phi0, t, Modulus -> p], p] === 0 &])]]];
  If[fl === {} || Exponent[fl[[1, 1]], K["t"]] > tragerOption["ResidueExtensionMaxDegree"], Return[None, Module]];
  s = Unique["Trager`Private`gfs"];
  phi = gfMod[(fl[[1, 1]] PowerMod[Coefficient[fl[[1, 1]], K["t"], Exponent[fl[[1, 1]], K["t"]]], -1, p]) /. K["t"] -> s, p];
  <|"F" -> fieldGFq[p, s, phi], "rho" -> s|>];

reduceResidueTo::usage = "reduceResidueTo[Fq, K, a, rho] maps the element a of the residue field K to the residue field Fq of the prime chosen by residuePrimeModP (GF(p) or GF(p^f)), sending K's generator to rho.";
reduceResidueTo[Fq_Association, K_Association, a_, rho_] :=
  If[Fq["Type"] === "GF", reduceResidue[K, a, Fq["p"], rho],
    kc[Fq, If[K["Type"] === "NF", kc[K, a] /. K["t"] -> rho, a]]];

generalFrameModP::usage = "generalFrameModP[B, Dn, p] re-shifts the curve of the general record B (variables B[\"x\"] = z, B[\"y\"]) over GF(p): z = b + 1/u with b in GF(p) such that Dn(b) != 0 and g(b, y) is irreducible of degree n mod p (u = infinity one inert place), y = V/u^k. Returns <|\"Bp\" -> the general record over fieldGF[p] (variables u, V), \"b\", \"k\", \"u\", \"V\"|>, or None when no such b exists (or the record cannot be built: a bad prime).";
generalFrameModP[B_Association, Dn_, p_Integer] := Module[
  {g = B["g"], y = B["y"], z = B["x"], m = B["m"], gp, b, k, u = Unique["u"], V = Unique["V"], gu, Bp, split},
  gp = gfMod[g, p];
  If[Exponent[gp, y] =!= m, Return[None, Module]];
  If[TrueQ[generalInfinityFrameForce], Return[generalFrameModPInfinity[B, p], Module]];
  b = If[TrueQ[generalSplitFrameForce], None, SelectFirst[Range[0, p - 1],
    Function[b0, gfMod[Dn /. z -> b0, p] =!= 0 &&
      With[{fl = Select[FactorList[gfMod[gp /. z -> b0, p], Modulus -> p], !FreeQ[#[[1]], y] &]},
        Length[fl] === 1 && fl[[1, 2]] === 1 && Exponent[fl[[1, 1]], y] === m]], None]];
  (* no inert fibre (Kummer curves at p = 2 mod 3, biquadratic covers): any
     unramified fibre over a b with Dn(b) != 0, the places over u = infinity
     several (generalFrameModPSplit, the unit-leading reduction of jacReduce) *)
  split = b === None && TrueQ[tragerOption["SplitFrame"]] && TrueQ[generalSplitFrameAllowed];
  If[split,
    b = SelectFirst[Range[0, p - 1],
      Function[b0, gfMod[Dn /. z -> b0, p] =!= 0 &&
        With[{gb = gfMod[gp /. z -> b0, p]},
          Exponent[gb, y] === m && gfMod[Discriminant[gb, y], p] =!= 0]], None]];
  (* no finite point: the record's own infinity (x = a, ordinary by the
     shift, no residue there), when it stays ordinary modulo p
     (generalFrameModPInfinity) *)
  If[b === None,
    Return[If[TrueQ[tragerOption["InfinityFrame"]], generalFrameModPInfinity[B, p], None], Module]];
  (* y regular over u = infinity (z = b) after y = V/u^k: deg_z of the
     coefficient of y^j at most k (m - j) *)
  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[gp, y, j], z]/(m - j)], {j, 0, m - 1}]]];
  gu = gfMod[Expand[Together[u^(m k) (gp /. {z -> b + 1/u, y -> V/u^k})]], p];
  Bp = catchTrager[generalCurve[gu, V, u, k, fieldGF[p]]];
  If[tragerFailQ[Bp], Return[None, Module]];
  If[split,
    Bp = generalFrameModPSplit[Bp, gfMod[gp /. z -> b, p], y, k, p];
    If[Bp === None, Return[None, Module]]];
  <|"Bp" -> Bp, "b" -> b, "k" -> k, "u" -> u, "V" -> V, "gb" -> gfMod[gp /. z -> b, p], "gy" -> y|>];

generalFrameModPInfinity::usage = "generalFrameModPInfinity[B, p] is the frame mod p at the record's own infinity z = infinity (the shift point x = a, where the integrand is regular): the record of g mod p in fresh variables u = z, V = y (no re-shift; y = yl z^k regular at infinity, k as for the finite frames), with the split-frame data (generalFrameModPSplit) unless the fibre at infinity -- Sum_j [z^(k (m - j))] c_j(z) yl^j -- is irreducible of degree m mod p (one inert place). None when infinity is not ordinary mod p (a degree drop, a ramified fibre) or the record cannot be built. Tried only when no finite point b gives a frame (tragerOption[\"InfinityFrame\"]).";
generalFrameModPInfinity[B_Association, p_Integer] := Module[
  {g = B["g"], y = B["y"], z = B["x"], m = B["m"], gp, u = Unique["u"], V = Unique["V"], yl = Unique["yl"], k, gb, gu, Bp, fl},
  gp = gfMod[g, p];
  If[Exponent[gp, y] =!= m || !FreeQ[Coefficient[gp, y, m], z] || gfMod[Coefficient[gp, y, m], p] === 0, Return[None, Module]];
  (* y regular over z = infinity after y = yl z^k (as the finite frames'
     y = V/u^k): deg_z of the coefficient of y^j at most k (m - j); the fibre
     there is Sum_j [z^(k (m - j))] c_j(z) yl^j *)
  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[gp, y, j], z]/(m - j)], {j, 0, m - 1}]]];
  gb = gfMod[Sum[Coefficient[Coefficient[gp, y, j], z, k (m - j)] yl^j, {j, 0, m}], p];
  If[Exponent[gb, yl] =!= m || gfMod[Discriminant[gb, yl], p] === 0, Return[None, Module]];
  gu = gfMod[gp /. {z -> u, y -> V}, p];
  Bp = catchTrager[generalCurve[gu, V, u, k, fieldGF[p]]];
  If[tragerFailQ[Bp], Return[None, Module]];
  fl = Select[FactorList[gb, Modulus -> p], !FreeQ[#[[1]], yl] &];
  If[!(Length[fl] === 1 && fl[[1, 2]] === 1 && Exponent[fl[[1, 1]], yl] === m),
    If[!TrueQ[tragerOption["SplitFrame"]] || !TrueQ[generalSplitFrameAllowed], Return[None, Module]];
    Bp = generalFrameModPSplit[Bp, gb, yl, k, p];
    If[Bp === None, Return[None, Module]]];
  <|"Bp" -> Bp, "b" -> Infinity, "k" -> k, "u" -> u, "V" -> V, "gb" -> gb, "gy" -> yl|>];

generalSplitFrameForce::usage = "generalSplitFrameForce (default False) is a test hook: when True, generalFrameModP skips the inert fibres and always takes the split frame (tragerOption[\"SplitFrame\"] must be True), so that the order of a class can be compared between the two frames at the same prime (the order is a class invariant).";
generalSplitFrameForce = False;

generalInfinityFrameForce::usage = "generalInfinityFrameForce (default False) is a test hook: when True, generalFrameModP takes the record's own infinity (generalFrameModPInfinity) at every prime, so that orders there can be compared with the finite frames' at the same prime.";
generalInfinityFrameForce = False;

generalFrameModPSplit::usage = "generalFrameModPSplit[Bp, gb, y, k, p] adds to the frame record Bp over GF(p) (variables u, V, y = V/u^k regular over u = infinity) the data of its fibre at infinity when that fibre has several places P_i (unramified: gb = g(b, y) squarefree of degree m): \"infUnit\" -> <|\"T\" -> T, \"ginf\" -> gb, \"y\" -> y|>. T is the constant matrix with u^(-delta_i) w_i = Sum_l T[[i, l]] y^l modulo v = 1/u, so a leading vector N at infinity (rowLeadAtInfinity) is the class N.T of O_inf/v O_inf = GF(p)[y]/(gb) = Prod_i GF(P_i), a unit exactly when gcd(N.T, gb) = 1 (jacReduce). None when T is not invertible (an internal inconsistency of the record: it then declines the prime).";
generalFrameModPSplit[Bp_Association, gb_, y_Symbol, k_Integer, p_Integer] := Module[
  {Fp = fieldGF[p], u = Bp["x"], m = Bp["m"], W = Bp["W"], dl = Bp["delta"], T},
  (* u^(-delta_i) W_il u^(k l) y^l: the coefficient of y^l is regular at v = 0
     (both bases are local integral bases at infinity); its value there is the
     leading coefficient when the degree is 0, else 0 *)
  T = Table[
    With[{d = rcDeg[Fp, W[[i, l + 1]], u] + k l - dl[[i]]},
      Which[d === -Infinity || d < 0, 0,
        d === 0, rcLeading[Fp, W[[i, l + 1]], u],
        True, Return[None, Module]]],
    {i, m}, {l, 0, m - 1}];
  If[gfMod[Det[T], p] === 0, Return[None, Module]];
  Append[Bp, "infUnit" -> <|"T" -> T, "ginf" -> gfMod[gb, p], "y" -> y|>]];

generalModPData::usage = "generalModPData[ctx, p] reduces the residue-divisor data ctx of generalLogPart (keys \"B\", \"r\", \"Dn\", \"K\", \"roots\", \"R\", \"Z\", \"degs\", \"coeffs\") at the prime p: <|\"p\", \"F\" -> fieldGF[p], \"Bp\", \"deltas\" -> the residue divisors over GF(p) in the re-shifted frame, \"h\" -> the class number|>, or None when p is not a good prime.";
generalModPData[ctx_Association, p_Integer] := Module[
  {B = ctx["B"], m, rho, rp, Fq, f, alphas, polys, fr, Fp = fieldGF[p], Bp, u, V, z, Y, rexpr, ru, el, dens, Dnp, Gp, nrm, disc, Z = ctx["Z"],
   deltas, h, R = ctx["R"]},
  m = B["m"]; z = B["x"]; Y = B["y"];
  If[p <= m, Return[gmNone["bound"], Module]];
  (* the constant field's prime of degree 1, as goodPrime requires: Q(i) needs
     p = 1 mod 4, radical constants a degree-1 prime of their field (gfMod
     reduces every constant through it) *)
  If[TrueQ[tragerConstantI] && Mod[p, 4] =!= 1, Return[gmNone["constant"], Module]];
  If[tragerAlgConstants =!= {} && gfConstRoot[p] === None, Return[gmNone["constant"], Module]];
  (* the residue data *)
  If[!denominatorsPrimeToQ[{ctx["r"], R}, p], Return[gmNone["B"], Module]];
  If[R =!= 1 && (!nonzeroModQ[Discriminant[R, Z], p] || !nonzeroModQ[R /. Z -> 0, p] ||
                 !nonzeroModQ[Coefficient[R, Z, Exponent[R, Z]], p]), Return[gmNone["B"], Module]];
  rp = residuePrimeModP[ctx["K"], p];
  If[rp === None, Return[gmNone["residue"], Module]];
  rho = rp["rho"]; Fq = rp["F"]; f = fieldDegree[Fq];
  (* the residue divisors as monic factors over K: a residue alpha is Z - alpha
     (the Q-basis construction), a factor f_k of R over Q(gamma) itself (the
     trace certificate); their reductions must stay squarefree, coprime and
     free of the root 0 *)
  polys = If[KeyExistsQ[ctx, "polys"], ctx["polys"], (Z - #) & /@ ctx["roots"]];
  If[!denominatorsPrimeToQ[polys, p], Return[gmNone["B"], Module]];
  alphas = Table[Expand[Sum[reduceResidueTo[Fq, ctx["K"], Coefficient[pf, Z, i], rho] Z^i, {i, 0, Exponent[pf, Z]}]], {pf, polys}];
  If[MemberQ[kc[Fq, # /. Z -> 0] & /@ alphas, 0] ||
     kDeg[Fq, kGCD[Fq, kc[Fq, Times @@ alphas], kc[Fq, D[Times @@ alphas, Z]], Z], Z] > 0, Return[gmNone["B"], Module]];
  (* the frame and the reduced curve: same genus, absolutely irreducible *)
  fr = generalFrameModP[B, ctx["Dn"], p];
  If[fr === None, Return[gmNone["frame"], Module]];
  Bp = fr["Bp"]; u = fr["u"]; V = fr["V"];
  If[Bp["genus"] =!= B["genus"] || Bp["dimL1"] =!= 1, Return[gmNone["genus"], Module]];
  (* over GF(p^f) an inert place of degree m splits into gcd(m, f) places:
     the unit-leading reduction of the split frame then applies *)
  If[f > 1 && !KeyExistsQ[Bp, "infUnit"],
    Bp = generalFrameModPSplit[Bp, fr["gb"], fr["gy"], fr["k"], p];
    If[Bp === None, Return[gmNone["split"], Module]]];
  (* the remainder r dz in the frame: z = b + 1/u, Y = V/u^k, dz = -du/u^2.
     Over a constant field Q(theta) a coefficient of r can have a denominator
     that vanishes at the chosen degree-1 prime above p although no rational
     denominator is divisible by p (1/(c0 + c1 Sqrt[2]) at Sqrt[2] = 3 mod 7):
     r is then not p-integral, p is a bad prime of the data, finitely many, and
     is skipped like the other "B" primes.  It used to be reduced anyway:
     PowerMod::ninv leaked and the run aborted with
     generalModPRemainderNotPolynomial (TRAGER_ADVERSARIAL_R3 D05). *)
  rexpr = afToY[B, ctx["r"], Y];
  If[Block[{gfNonIntegralSkip = True}, Catch[
       ru = If[fr["b"] === Infinity,
         (* the record's own coordinates: z = u, Y = V, dz = du *)
         rc[Fp, Together[rexpr /. {z -> u, Y -> V}]],
         rc[Fp, Together[-(rexpr /. {z -> fr["b"] + 1/u, Y -> V/u^fr["k"]})/u^2]]];
       el = elementFromExpr[Fp, Bp, ru, V];
       dens = Denominator[rc[Fp, #]] & /@ el;
       (* kLCM, the field layer's lcm mod p (pairwise, constants dropped) *)
       Dnp = kMonic[Fp, kLCM[Fp, dens, u], u];
       Gp = kc[Fp, rc[Fp, # Dnp]] & /@ el;
       True, gfNonIntegral]] =!= True, Return[gmNone["B"], Module]];
  If[!AllTrue[Gp, PolynomialQ[#, u] &], throwInternal["generalModPRemainderNotPolynomial", <|"p" -> p|>]];
  nrm = kc[Fp, generalResidueNorm[Fp, Bp, Gp, Dnp, Z]];
  disc = curveDiscriminant[Fp, Bp];
  deltas = Table[
    With[{Da = residueFactorSupport[Fq, Bp, nrm, Dnp, alphas[[i]], Z]},
      residueFactorIdeal[Fq, Bp, Gp, Dnp, Da, alphas[[i]], Z,
        If[kDeg[Fq, kGCD[Fq, Da, disc, u], u] <= 0, 1, m]]],
    {i, Length[alphas]}];
  (* each reduced divisor has the degree of its characteristic-0 counterpart *)
  If[(idealNormDegree[Fq, Bp, #] & /@ deltas) =!= ctx["degs"], Return[gmNone["degrees"], Module]];
  (* the class number: now when its place counts are cheap (as before), on
     demand otherwise (generalModPClassNumber) -- an order found by the small
     multiples, or a prime used only to confirm an order (generalOrderModPGiven),
     never needs it.  The range test stays here, so the primes accepted are
     the same *)
  (* above the place-count range (p^genus > 4*10^7) the class number cannot
     be had; such a prime still serves as the SECOND prime of the two-prime
     rule and as the screening prime, which read no class number
     (generalOrderModPGiven, generalTorsionScreen): generalGoodPrimesScan
     takes it only after a first prime within the range *)
  h = If[TrueQ[tragerOption["LazyClassNumber"]] && p^B["genus"] > tragerOption["EagerClassNumberMaxOrder"],
    If[p^B["genus"] > 4*10^7 && !TrueQ[tragerOption["SecondPrimeUnbounded"]] &&
       !generalKedlayaRecordQ[<|"B" -> B|>, p], None, Missing["Lazy"]],
    generalClassNumberMemo[B["g"], Y, z, p, B["genus"], f]];
  If[h === None, Return[gmNone["range"], Module]];
  <|"p" -> p, "F" -> Fq, "f" -> f, "Bp" -> Bp, "deltas" -> deltas, "h" -> h, "g" -> B["g"], "Y" -> Y, "z" -> z,
    "genus" -> B["genus"]|>];

generalModPClassNumber::usage = "generalModPClassNumber[md] is the class number h of the reduced curve of md (generalModPData): md[\"h\"] when it was computed with the prime, otherwise generalClassNumber now (memoised on the curve and prime). A Decline when the place counts are not available.";
generalModPClassNumber[md_Association] := Module[{h = md["h"]},
  If[IntegerQ[h], Return[h, Module]];
  If[!KeyExistsQ[md, "f"], throwInternal["generalModPClassNumberNoResidueDegree", <|"p" -> md["p"]|>]];
  h = generalClassNumberMemo[md["g"], md["Y"], md["z"], md["p"], md["genus"], md["f"]];
  If[!IntegerQ[h], throwUnimplemented["TorsionGeneral:class-number",
    "general torsion: no class number modulo " <> ToString[md["p"]] <> " (the place counts over GF(p^k), k <= genus, were not available)"]];
  h];

generalClassNumberMemo::usage = "generalClassNumberMemo[g, y, z, p, genus, f] is generalClassNumber, memoised on the REDUCED curve gfMod[g, p] (with y, z, p, genus, f): the reduction of a curve with algebraic constants depends on the constant field in use (gfConstImage maps Sqrt[2] through the degree-1 prime of tragerExtension[]), so the unreduced g does not identify the curve over GF(p) (R4-D01).";
generalClassNumberMemo[g_, y_Symbol, z_Symbol, p_Integer, genus_Integer, f_Integer : 1] := Module[{key},
  (* the key is what the class number is a function of: the curve over GF(p).
     Keyed on the unreduced g, a curve over Q(Sqrt[2]) and the same spelling
     over Q(2^(1/4)) (where Sqrt[2] reduces to r^2 for another root r) shared
     one entry -- twists with different class numbers, h = 81 cached where
     h = 33 was true at p = 7; only the Lagrange guard kept that from a false
     verdict.  generalLPolynomial reduces g by the same gfMod first, so the key
     adds one reduction of a polynomial (memoised per atom). *)
  key = {gfMod[g, p], y, z, p, genus, f};
  If[KeyExistsQ[generalClassNumberTable, key], generalClassNumberTable[key],
    generalClassNumberTable[key] = generalClassNumber[g, y, z, p, genus, f]]];
generalClassNumberTable::usage = "generalClassNumberTable is the memo of generalClassNumberMemo: an Association keyed by {reduced curve, y, z, p, genus, f}.";
generalClassNumberTable = <||>;

generalClassModP::usage = "generalClassModP[md, c] is the reduced class over GF(p) (md from generalModPData) of the divisor Sum_i c_i delta_i. Small c: the ideal Prod delta_i^c_i, reduced once. Large c (trace functionals reach c_i ~ 10^4): the degree-0 lattice route, generalClassModPLattice.";
generalClassModP[md_Association, c_List] := Module[{Fp = md["F"], Bp = md["Bp"], J},
  If[TrueQ[tragerOption["ModularIdeals"]] && Max[Abs[c]] > tragerOption["DirectClassMaxCoefficient"],
    Return[generalClassModPLattice[md, c], Module]];
  generalClassModPDirect[md, c]];

generalClassModPDirect::usage = "generalClassModPDirect[md, c] is generalClassModP by one ideal product Prod delta_i^c_i and one reduction.";
generalClassModPDirect[md_Association, c_List] := Module[{Fp = md["F"], Bp = md["Bp"], J},
  J = idealUnit[Bp];
  Do[If[c[[i]] =!= 0, J = idealTimes[Fp, Bp, J, idealPower[Fp, Bp, md["deltas"][[i]], c[[i]]]]], {i, Length[c]}];
  jacClass[Fp, Bp, J, 0]];

degreeZeroBasis::usage = "degreeZeroBasis[d] is {U, g} for an integer vector d (r >= 1 entries): U unimodular (r x r, integer) with U . d = {g, 0, ..., 0}, g = gcd(d) up to sign; rows 2..r of U are then a basis of the lattice {v in Z^r : v . d = 0}. Built by extended Euclid steps on pairs, as a Hermite form of the column d.";
degreeZeroBasis[d_List] := Module[{r = Length[d], U = IdentityMatrix[Length[d]], w = d, g, s, t, a, b, r1, ri},
  Do[
    Which[
      w[[i]] === 0, Null,
      w[[1]] === 0, U[[{1, i}]] = U[[{i, 1}]]; w[[{1, i}]] = w[[{i, 1}]],
      True,
        a = w[[1]]; b = w[[i]];
        {g, {s, t}} = ExtendedGCD[a, b];
        r1 = U[[1]]; ri = U[[i]];
        U[[1]] = s r1 + t ri; U[[i]] = (b/g) r1 - (a/g) ri;
        w[[1]] = g; w[[i]] = 0],
    {i, 2, r}];
  {U, w[[1]]}];

generalClassModPLattice::usage = "generalClassModPLattice[md, c] is generalClassModP for large c without the ideal Prod delta_i^c_i (degree ~ Sum |c_i| deg delta_i, whose one reduction is a weak Popov form of that degree). The integer vectors v with Sum v_i deg delta_i = 0 form a lattice with basis u_2..u_r (degreeZeroBasis), c = Sum lambda_k u_k, and the class of c is Sum lambda_k [u_k]: each [u_k] (small entries) by the direct route, then multiples and sums of reduced classes (jacMultiple, jacAdd), whose degrees stay bounded. The class is the same; its reduced representative may differ (P has degree n, the reduced form is not unique), which no caller reads: the order mod p is a class invariant.";
generalClassModPLattice[md_Association, c_List] := Module[
  {Fp = md["F"], Bp = md["Bp"], degs, U, g, lam, acc = None, cls},
  degs = idealNormDegree[Fp, Bp, #] & /@ md["deltas"];
  If[c . degs =!= 0, throwInternal["generalClassModPDegree", <|"c" -> c, "degs" -> degs|>]];
  {U, g} = degreeZeroBasis[degs];
  lam = LinearSolve[Transpose[U], c];
  If[!VectorQ[lam, IntegerQ] || (lam[[1]] =!= 0 && g =!= 0) || lam . U =!= c,
    throwInternal["generalClassModPLattice", <|"c" -> c, "U" -> U|>]];
  Do[
    If[lam[[k]] =!= 0,
      cls = jacMultiple[Fp, Bp, generalClassModPDirect[md, Sign[lam[[k]]] U[[k]]], Abs[lam[[k]]]];
      acc = If[acc === None, cls, jacAdd[Fp, Bp, acc, cls]]],
    {k, Length[lam]}];
  If[acc === None, generalClassModPDirect[md, 0 c], acc]];

generalOrderModP::usage = "generalOrderModP[md, c] is the order of the class of Sum_i c_i delta_i in Jac(C_p)(GF(p)): a divisor of the class number h, found by removing primes of h while the class stays annihilated. h c != 0 is an internal error (Lagrange). When h was not computed with the prime (generalModPData), the multiples k cl, k <= tragerOption[\"SmallOrderSearch\"], are tried first: the least k with k cl = 0 is the order, and h is never needed.";
generalOrderModP[md_Association, c_List] := Module[{Fp = md["F"], Bp = md["Bp"], cl, h, o = 1, Q, k},
  cl = jacWithGenerators[Fp, Bp, generalClassModP[md, c]];
  If[jacZeroQ[cl], Return[1, Module]];
  If[!IntegerQ[md["h"]],
    With[{os = generalSmallOrderModP[md, cl, tragerOption["SmallOrderSearch"]]},
      If[os =!= None, Return[os, Module]]]];
  h = generalModPClassNumber[md];
  (* The order one prime at a time: for h = Prod pr^e, the pr-part of the
     order is the least pr^k with pr^k (h/pr^e) cl = 0, k <= e.  One multiple
     by h/pr^e and at most e multiplications by pr per prime, instead of a
     multiple by o/pr for every prime factor stripped from o.  Lagrange
     (h cl = 0) is asserted at every prime: pr^e (h/pr^e) cl = h cl. *)
  Do[
    With[{pr = pe[[1]], e = pe[[2]]},
      Q = If[h === pr^e, cl, jacMultiple[Fp, Bp, cl, h/pr^e]];
      k = 0;
      While[!jacZeroQ[Q] && k < e, Q = jacMultiple[Fp, Bp, Q, pr]; k++];
      If[!jacZeroQ[Q], throwInternal["generalTorsionLagrange", <|"p" -> md["p"], "h" -> h|>]];
      o *= pr^k],
    {pe, FactorInteger[h]}];
  o];

generalSmallOrderModP::usage = "generalSmallOrderModP[md, cl, bound] is the least k <= bound with k cl = 0 (cl a nonzero reduced class over md's prime, carrying its generators), by successive additions; None when there is none. Exact: k cl is formed for every k in turn.";
generalSmallOrderModP[md_Association, cl_Association, bound_Integer] := Module[{Fp = md["F"], Bp = md["Bp"], Q = cl},
  Do[
    Q = jacAdd[Fp, Bp, Q, cl];
    If[jacZeroQ[Q], Return[k, Module]],
    {k, 2, bound}];
  None];

generalClassTimes::usage = "generalClassTimes[md, cl, N] is the class N cl over md's prime (N >= 0).";
generalClassTimes[md_Association, cl_Association, N_Integer] :=
  If[N === 0, <|"J" -> idealUnit[md["Bp"]], "d" -> 0, "H" -> {}|>, If[N === 1, cl, jacMultiple[md["F"], md["Bp"], cl, N]]];

generalOrderModPGiven::usage = "generalOrderModPGiven[md, c, op, p] is {n0q, pq}, the prime-to-pq part and the p-part of the order o_q of the class cl of Sum_i c_i delta_i at md's prime q, as far as generalTorsionOrder reads them, given the order op of the same divisor at the prime p -- without the class number at q. With M the prime-to-pq part of op and W = weilBound[q, genus] >= o_q: S = q^a M cl, q^a > W, has the order o_q / gcd(o_q, q^a M); pq is the least p^b <= W with p^b S = 0, and n0q = M exactly when such a b exists and (M/l) q^a pq cl != 0 for every prime l of M. Otherwise n0q is reported as None (the prime-to-pq parts differ).";
generalOrderModPGiven[md_Association, c_List, op_Integer, p_Integer] := Module[
  {q = md["p"], W, cl, M, a, S, b = 0, T},
  (* the Weil bound of the residue field GF(q^f): every record of
     generalModPData carries "f"; a record without it would silently bound
     over GF(q) instead (R4 hardening item 3) *)
  If[!KeyExistsQ[md, "f"], throwInternal["generalOrderModPGivenNoResidueDegree", <|"p" -> q|>]];
  cl = jacWithGenerators[md["F"], md["Bp"], generalClassModP[md, c]];
  W = weilBound[q^md["f"], md["genus"]];
  M = op/(pPart[op, p] pPart[op, q]);
  a = 1; While[q^a <= W, a++];
  S = generalClassTimes[md, cl, q^a M];
  While[!jacZeroQ[S] && p^b <= W, S = generalClassTimes[md, S, p]; b++];
  (* a prime other than p, q left in o_q beyond M: the parts differ *)
  If[!jacZeroQ[S], Return[{None, None}, Module]];
  (* o_q divides q^a M p^b; its l-part for a prime l of M is M's exactly
     when (M/l) q^a p^b cl != 0 *)
  Do[
    T = generalClassTimes[md, cl, (M/l) q^a p^b];
    If[jacZeroQ[T], Return[{None, None}, Module]],
    {l, First /@ FactorInteger[M] /. {1} -> {}}];
  (* p^b is the p-part of o_q: q^a M is prime to p *)
  {M, p^b}];

(* -------------------------------------------------------------------------- *)
(* The good-prime bound (docs/notes/TRAGER_PLAN.md, "The good-prime bound").  *)
(*                                                                            *)
(* Every condition generalModPData tests at p is of one of three kinds:        *)
(*   density -- p = 1 mod 4 under I, a degree-1 prime of the constant field,  *)
(*              a degree-1 prime of the residue field compatible with it: met *)
(*              by every prime that splits completely in the Galois closure L *)
(*              of K(constants, i), a set of density 1/[L:Q] (Chebotarev);    *)
(*   finite  -- the denominators and leading coefficients, disc R, R(0), the  *)
(*              reduced residues squarefree and nonzero, disc mu: each fails  *)
(*              only at the primes dividing one nonzero number;               *)
(*   derived -- the frame (a split point), the genus and absolute             *)
(*              irreducibility of the reduction, the degrees of the reduced   *)
(*              residue divisors, the class number at a first prime above the *)
(*              place-count range (Tuitman's algorithm): implied at every p > *)
(*              P0 outside the finite set of generalCurveBound (and, for the  *)
(*              class number, of c["TuitmanBadPrimes"]).                      *)
(* So the scan needs no bound: it ends at the first k good primes, which      *)
(* exist.  The bad sets are a filter, not a trust assumption: every condition *)
(* is still tested at every prime, and a derived condition failing at a prime *)
(* outside the bad set is a bug of the derivation (throwInternal), never a     *)
(* silent decline.  A prime in a bad set is still tried (it may well be good: *)
(* the bound is sufficient, not necessary), so the primes chosen -- and every *)
(* verdict -- are those of the former scan.                                   *)
(*                                                                            *)
(* Three searches are outside the theorem and keep a bound, each with a       *)
(* complete alternative or an explicit report: the inert-frame preference of  *)
(* the Q-basis construction (generalSplitFrameAllowed = False; the split      *)
(* frames are the complete fallback), the former-scope options (a test hook), *)
(* and a curve whose equation carries algebraic constants above the place-   *)
(* count range, where Tuitman's algorithm is run on a lift of the reduction   *)
(* (a model over Q of a different curve): TorsionGeneral:class-number.        *)
(* -------------------------------------------------------------------------- *)

generalModPWhy::usage = "generalModPWhy is the reason of the last None returned by generalModPData: \"bound\" (p <= n), \"constant\" or \"residue\" (a density condition), \"B\" (a finite condition), \"frame\", \"genus\", \"split\", \"degrees\" (derived conditions) or \"range\" (no class number in range under the former-scope options).";
generalModPWhy = None;
generalModPDataLogged::usage = "generalModPDataLogged[ctx, p] is generalModPData[ctx, p], the call of the good-prime search. While Trager`$GoodPrimeLog is a list (it is None by default: then nothing else is done) the outermost call appends {p, reason} to it -- reason generalModPWhy at a None, \"good\" otherwise -- and sets Trager`$GoodPrimeRecord to the public view of ctx (goodPrimePublicRecord).";
generalModPDataLogged[ctx_Association, p_Integer] :=
  If[ListQ[Trager`$GoodPrimeLog] && !TrueQ[generalPrimeLogBusy],
    Block[{generalPrimeLogBusy = True},
      With[{r = generalModPData[ctx, p]},
        Trager`$GoodPrimeRecord = goodPrimePublicRecord[ctx, generalRecordBack];
        AppendTo[Trager`$GoodPrimeLog, {p, If[r === None, generalModPWhy, "good"]}];
        r]],
    generalModPData[ctx, p]];
generalRecordBack::usage = "generalRecordBack is None, or, while integrateGeneralCurve builds the log part, the rules {z -> 1/(x - a), Y -> (x - a)^(-k) lc y} from the variables of its record (the shifted model x = a + 1/z) back to the integrand's x and y, for Trager`$GoodPrimeRecord.";
generalRecordBack = None;
goodPrimePublicRecord::usage = "goodPrimePublicRecord[ctx, back] is the public view of the residue-divisor context ctx of the good-prime search, for Trager`$GoodPrimeRecord: the record's variables generalZ and generalYv written as Trager`z and Trager`Y, the symbols made by Unique (the residue field generator, Z) without their session counters (tragerPublicForm), no private symbol; with the key \"Back\" -> {z -> 1/(x - a), Y -> ...} to the integrand's variables when back is a list (generalRecordBack). The record stays on the shifted model x = a + 1/z, in z.";
goodPrimePublicRecord[ctx_Association, back_] := Module[{zy = {generalZ -> Trager`Private`z, generalYv -> Trager`Private`Y}, r},
  r = ctx /. zy;
  If[ListQ[back], r = Append[r, "Back" -> (back /. zy)]];
  tragerPublicForm["Trager`", "Trager`Private`", r, HoldComplete[{tragerParams, tragerBodyIntegrand, back}]]];

gmNone::usage = "gmNone[why] records why in generalModPWhy and is None (generalModPData's failure value).";
gmNone[why_String] := (generalModPWhy = why; None);

tragerOption["UnguaranteedPrimeTries"] = 60;

generalRationalModel::usage = "generalRationalModel[g, y, z] is {G, s}: G = s g the primitive integral multiple of the curve g(z, y) when its coefficients are rational (s rational), or None when g carries algebraic constants. At every p prime to s and to the denominators of g, G mod p is a unit multiple of g mod p: the same curve.";
generalRationalModel[g_, y_Symbol, z_Symbol] := generalRationalModel[g, y, z] = Module[{cs, d, c},
  cs = Flatten[CoefficientList[Expand[g], {z, y}]];
  If[!AllTrue[cs, MatchQ[#, _Integer | _Rational] &], Return[None, Module]];
  d = LCM @@ Denominator[cs]; c = GCD @@ (d cs);
  {Expand[d g/c], d/c}];

generalClassNumberCurve::usage = "generalClassNumberCurve[g, y, z, p] is the rational model of the curve g (generalRationalModel) when g is over Q and p is prime to its scaling and to the denominators of g -- then its reduction is a unit multiple of g mod p, the same curve, and one model serves every prime, so Tuitman's exact data are built once and c[\"TuitmanBadPrimes\"] applies -- or None.";
generalClassNumberCurve[g_, y_Symbol, z_Symbol, p_Integer] := Module[{rm = generalRationalModel[g, y, z]},
  If[rm =!= None && Mod[Numerator[rm[[2]]] Denominator[rm[[2]]], p] =!= 0 && denominatorsPrimeToQ[g, p],
    rm[[1]], None]];

generalCurveBound::usage = "generalCurveBound[ctx] is the finite data of the derived conditions of generalModPData on the record ctx[\"B\"] and the remainder's denominator ctx[\"Dn\"]: <|\"q\" -> the quantities whose reduction must be nonzero (lc_z of lc_y(g), and lc_z(h), disc_z(h) for h the squarefree part of lc_y(g) disc_y(g) Dn), \"P0\" -> Max[n, deg h]|>, or None when the data degenerate (h = 0 or disc h = 0: no classification). Theorem G of TRAGER_PLAN.md: at a prime p > P0 at which every q is nonzero and the finite conditions hold, the reduction has a split frame, the same genus, is absolutely irreducible, and its residue divisors have their degrees.";
generalCurveBound[ctx_Association] := generalCurveBoundMemo[ctx["B"]["g"], ctx["B"]["y"], ctx["B"]["x"], ctx["B"]["m"], ctx["Dn"]];
generalCurveBoundMemo::usage = "generalCurveBoundMemo[g, y, z, n, Dn] is generalCurveBound for the record curve g(z, y) of degree n in y and the denominator Dn, memoised.";
generalCurveBoundMemo[g_, y_Symbol, z_Symbol, m_Integer, Dn_] := generalCurveBoundMemo[g, y, z, m, Dn] = Module[{lcy, H, h, dh},
  lcy = Coefficient[g, y, m];
  H = Expand[lcy Discriminant[g, y] Dn];
  If[H === 0 || !PolynomialQ[H, z], Return[None, Module]];
  (* the squarefree part over the field of the record: with algebraic
     constants (radicals, Root objects) PolynomialGCD over Q takes them for
     opaque coefficients and missed the squares of K -- the bad set of
     Theorem G came out wrong, and a derived condition failing at a bad prime
     read as the internal error generalGoodPrimeBound (R5-D01: an integrand on
     y^4 - 3 Sqrt[2] (x^3 + 1)^2, where v0.7295 gave the certificate) *)
  If[(tragerAlgConstants =!= {} || TrueQ[tragerConstantI]) && !FreeQ[H, (_Power | _Root)?tragerConstAtomQ | _Complex],
    With[{K = constNF[]},
      Module[{Hk = kc[K, H], hk, dk},
        hk = If[FreeQ[Hk, z], Hk, kExactQuo[K, Hk, kGCD[K, Hk, D[Hk, z], z], z]];
        dk = If[Exponent[hk, z] >= 1, kc[K, Discriminant[hk, z]], 1];
        If[dk === 0, Return[None, Module]];
        h = Expand[constFieldReadback[K, hk]];
        dh = Expand[constFieldReadback[K, dk]]]],
    h = If[FreeQ[H, z], H, Expand[Together[H/PolynomialGCD[H, D[H, z]]]]];
    If[!PolynomialQ[h, z], Return[None, Module]];
    dh = If[Exponent[h, z] >= 1, Discriminant[h, z], 1]];
  If[dh === 0, Return[None, Module]];
  <|"q" -> {Coefficient[lcy, z, Exponent[lcy, z]], Coefficient[h, z, Exponent[h, z]], dh},
    "P0" -> Max[m, Exponent[h, z]]|>];

generalCurveGoodQ::usage = "generalCurveGoodQ[ctx, p] is True when p lies outside the finite bad set of generalCurveBound: p > P0, the coefficients of the record's curve and of the quantities q are p-integral and every q is nonzero mod p (at the constant field's chosen degree-1 prime). It is the hypothesis of Theorem G, sufficient and not necessary: False means only that the theorem does not vouch for p in advance (so for every p <= P0). The search tests each condition at such a prime all the same and uses it when all of them hold.";
generalCurveGoodQ[ctx_Association, p_Integer] := Module[{cb = generalCurveBound[ctx]},
  cb =!= None && p > cb["P0"] && denominatorsPrimeToQ[{ctx["B"]["g"], ctx["Dn"], cb["q"]}, p] &&
    AllTrue[cb["q"], nonzeroModQ[#, p] &]];

generalTuitmanBound::usage = "generalTuitmanBound[g, y, z] is c[\"TuitmanBadPrimes\"] of the curve g(z, y) = 0 over Q, {a, {q_1, ...}}: Tuitman's algorithm meets its hypotheses (and its pinned record is tried first) at every prime p > deg_y g dividing no q_i (Theorem T of TRAGER_PLAN.md). None when no usable record exists.";
generalTuitmanBound[g_, y_Symbol, z_Symbol] := generalTuitmanBound[g, y, z] =
  With[{r = Quiet[AlgebraicCurve[g, {z, y}]["TuitmanBadPrimes"]]},
    If[MatchQ[r, {_Integer, {___Integer}}], r, None]];

generalKernelModeQ::usage = "generalKernelModeQ[] is True under the options with which the class number at a first prime above the place-count range comes from the p-adic kernels with Tuitman's algorithm as the complete fallback (the defaults): KedlayaLPolynomial, TuitmanLPolynomial and KedlayaMixed (the \"Automatic\" kernel) True, and KedlayaAbove at most the place-count range.";
generalKernelModeQ[] := TrueQ[tragerOption["KedlayaLPolynomial"]] && TrueQ[tragerOption["TuitmanLPolynomial"]] &&
  TrueQ[tragerOption["KedlayaMixed"]] && TrueQ[tragerOption["KedlayaAbove"] <= 4*10^7];

generalScanModeQ::usage = "generalScanModeQ[] is True when the good-prime scan is complete (Theorem S of TRAGER_PLAN.md): the defaults -- split frames allowed (tragerOption[\"SplitFrame\"], generalSplitFrameAllowed), the second prime unbounded, and generalKernelModeQ.";
generalScanModeQ[] := TrueQ[tragerOption["SplitFrame"]] && TrueQ[generalSplitFrameAllowed] &&
  TrueQ[tragerOption["SecondPrimeUnbounded"]] && generalKernelModeQ[];

generalDeadlineQ::usage = "generalDeadlineQ[] is True when the innermost TimeConstrained budget has run out (a kernel that stopped for it proves nothing about the prime).";
generalDeadlineQ[] := With[{t = Internal`TimeConstrainedRemaining[]}, NumericQ[t] && t <= 0];

generalGoodPrimes::usage = "generalGoodPrimes[ctx, k] is a list of k reductions (generalModPData) at the least good primes, in increasing order. The residue field is reduced at primes of degree 1 first, as before; only when fewer than k such primes are found, and the caller allows it (generalExtensionFallback), is the search repeated with primes of higher degree allowed (residuePrimeModP, GF(p^f)). Under the default options the scan is complete (generalGoodPrimesScan) and fewer than k is an internal error; a bounded search outside the theorem reports TorsionGeneral:class-number (a curve with algebraic constants in its equation, no class number at a first prime above the place-count range) or Incomplete (the inert-frame preference, the former-scope options).";
generalGoodPrimes[ctx_Association, k_Integer, p0_Integer : 0] := Module[{r},
  (* with the native GF(p^f) kernels the extension primes are cheap: allowed in
     the first scan (tragerOption["ResidueExtensionFirst"]), so a small prime of
     degree f comes before a large prime of degree 1 *)
  r = Block[{generalResidueExtensionAllowed = TrueQ[tragerOption["ResidueExtensionFirst"]] &&
        TrueQ[tragerOption["ResidueExtension"]] && nativeQ[] && TrueQ[tragerOption["NativeGFq"]]},
    generalGoodPrimesScan[ctx, k, p0]];
  If[Length[r[[1]]] < k && TrueQ[tragerOption["ResidueExtension"]] && TrueQ[generalExtensionFallback],
    r = Block[{generalResidueExtensionAllowed = True}, generalGoodPrimesScan[ctx, k, p0]]];
  If[Length[r[[1]]] < k,
    Which[
      r[[2]] === "kernel" && generalScanModeQ[],
        throwUnimplemented["TorsionGeneral:class-number",
          "general torsion: no class number at a first prime above the place-count range (the curve's equation has algebraic constants: Tuitman's algorithm takes a model over Q, and the lift of the reduction it was given failed its hypotheses at every prime tried)",
          <|"found" -> Length[r[[1]]], "tried" -> r[[3]]|>],
      generalScanModeQ[],
        (* Theorem S: under the defaults the scan ends only with k primes *)
        throwInternal["TorsionGeneral:no-good-primes", <|"found" -> Length[r[[1]]], "stop" -> r[[2]]|>],
      True,
        throwIncomplete["general torsion: no good primes in the bounded search of a restricted mode (the inert-frame preference or the former-scope options; the default scan is complete)",
          <|"found" -> Length[r[[1]]], "stop" -> r[[2]], "site" -> "TorsionGeneral:restricted-scan"|>]]];
  r[[1]]];

generalGoodPrimesScan::usage = "generalGoodPrimesScan[ctx, k, p0] is the search of generalGoodPrimes: {found, stop, tried} with found up to k reductions at the least good primes above p0. Under the defaults (generalScanModeQ) it has no bound and ends with k reductions (Theorem S of TRAGER_PLAN.md: the good primes have positive density); a failure of a derived condition at a prime outside the bad set of generalCurveBound, or of the kernel's class number at a prime outside c[\"TuitmanBadPrimes\"], is an internal error. Outside the theorem the bound tragerOption[\"UnguaranteedPrimeTries\"] (60) remains: in a restricted mode (the inert-frame preference, the former-scope options) every prime tried counts, as in the former search; under the defaults only a kernel failure on a lifted model (or place counts declining in range) counts. stop names the last reason (None: the loop condition of a former-scope mode ended it).";
generalGoodPrimesScan[ctx_Association, k_Integer, p0_Integer] := Module[
  {found = {}, p = NextPrime[Max[ctx["B"]["m"], p0]], md, why, cn, ung = 0, stop = None, B = ctx["B"], gm, tb,
   splitOK = TrueQ[tragerOption["SplitFrame"]] && TrueQ[generalSplitFrameAllowed], full = generalScanModeQ[]},
  (* the FIRST prime of a pair needs its class number (the exact order there,
     generalOrderModP): place counts for p^genus <= 4*10^7, the p-adic
     kernels above; the second prime and a single screening prime (k = 1)
     read none (Weil bound, generalOrderModPGiven) and may be as large as the
     search goes (tragerOption["SecondPrimeUnbounded"]; False: every prime in
     range).  Under the defaults the loop condition always holds (Tuitman's
     algorithm takes every odd p > n) *)
  While[Length[found] < k && ung < tragerOption["UnguaranteedPrimeTries"] &&
        (TrueQ[tragerOption["SecondPrimeUnbounded"]] && (Length[found] > 0 || k === 1) ||
         p^B["genus"] <= 4*10^7 ||
         generalKedlayaRecordQ[ctx, p]),
    (* a restricted mode keeps the former search exactly: every prime tried
       counts toward the bound (the same primes, the same cost) *)
    If[!full, ung++; stop = "restricted"];
    generalModPWhy = None;
    md = generalModPDataLogged[ctx, p];
    If[md === None,
      why = generalModPWhy;
      Which[
        (* a derived condition: implied outside the bad set (Theorem G) *)
        MemberQ[{"genus", "split", "degrees"}, why] || (why === "frame" && splitOK),
          (* over a constant field the bad set of Theorem G is not complete:
             a coefficient whose algebraic denominator vanishes at the chosen
             prime (1/(c0 + c1 Sqrt[2]) at Sqrt[2] = 3 mod 7, R3-D05) is not
             among its integers, so a failure there is a bad prime, skipped;
             the internal error stays for records over Q *)
          If[generalCurveGoodQ[ctx, p] && !generalDeadlineQ[] && tragerAlgConstants === {} && !TrueQ[tragerConstantI],
            throwInternal["generalGoodPrimeBound", <|"p" -> p, "why" -> why, "P0" -> generalCurveBound[ctx]["P0"]|>]],
        (* no inert fibre where only inert frames are allowed; no class
           number in range under the former-scope options: outside Theorem S *)
        why === "frame" || why === "range",
          If[full, ung++]; stop = why];
      (* density, finite, below P0: the next prime *)
      Null];
    (* a first prime above the place-count range must have its class number
       (memoised, so the order search reuses it) *)
    If[md =!= None && found === {} && p^B["genus"] > 4*10^7,
      cn = Quiet[catchTrager[generalModPClassNumber[md]]];
      If[tragerFailQ[cn] && !tragerRetryableQ[cn], Throw[cn, "TragerFail"]];
      If[!IntegerQ[cn],
        md = None;
        gm = generalRationalModel[B["g"], B["y"], B["x"]];
        (* the bound applies to the model actually given to the kernel *)
        tb = If[gm =!= None && generalKernelModeQ[] && generalClassNumberCurve[B["g"], B["y"], B["x"], p] =!= None,
          generalTuitmanBound[gm[[1]], B["y"], B["x"]], None];
        Which[
          generalDeadlineQ[], Null,
          (* Theorem T: Tuitman's algorithm (the complete fallback of the
             "Automatic" kernel) meets its hypotheses outside its bad set *)
          tb =!= None,
            If[p > B["m"] && AllTrue[tb[[2]], Mod[#, p] =!= 0 &],
              throwInternal["generalFirstPrimeKernel", <|"p" -> p, "shift" -> tb[[1]]|>]],
          (* Theorem T': a curve with algebraic constants, Tuitman's
             algorithm on the record over K (TuitmanK.m) meets its hypotheses
             outside its bad set, at a degree-1 prime above p *)
          gm === None && generalKernelModeQ[] && TrueQ[tragerOption["TuitmanOverK"]] &&
            !kedlayaCurveQ[gfMod[B["g"], p], B["y"]] && ListQ[tuitmanKBadNorms[B["g"], B["y"], B["x"]]],
            If[p > B["m"] && IntegerQ[gfConstRoot[p]] && AllTrue[tuitmanKBadNorms[B["g"], B["y"], B["x"]], Mod[#, p] =!= 0 &],
              throwInternal["generalFirstPrimeKernelK", <|"p" -> p|>]],
          (* a lifted model with no record over K, no usable Tuitman record,
             or the former-scope options *)
          True, If[full, ung++]; stop = "kernel"]]];
    If[md =!= None, AppendTo[found, md]];
    p = NextPrime[p]];
  {found, stop, ung}];

generalSplitFrameAllowed::usage = "generalSplitFrameAllowed (default True) lets generalFrameModP fall back to a split frame (tragerOption[\"SplitFrame\"]). The Q-basis construction blocks it to False for its first search, so that it keeps its former primes and, without them, the small multiples from images; the split frames serve there only when those find nothing (generalBasisLogPart).";
generalSplitFrameAllowed = True;

generalExtensionFallback::usage = "generalExtensionFallback (default False) lets generalGoodPrimes repeat a failed search with residue fields reduced at primes of degree f > 1 (GF(p^f), the package routines: slow). Set by generalBasisLogPart for its last resort, where the alternative is no verdict at all.";
generalExtensionFallback = False;

generalResidueExtensionAllowed::usage = "generalResidueExtensionAllowed is True inside the second search of generalGoodPrimes, which may reduce the residue field at a prime of degree f > 1 (residuePrimeModP).";
generalResidueExtensionAllowed = False;

generalTorsionScreen::usage = "generalTorsionScreen[ctx, mds, c, N] tests the only possible order N of the divisor Sum_i c_i delta_i (generalTorsionOrder at the primes of mds) at one further good prime p3 before the exact test of N delta, whose ideal power is costly for a large N: a torsion divisor of order N reduces to a class whose order o3 divides N and has the same prime-to-p3 part (reduction is injective on prime-to-p3 torsion). A mismatch is a NonElementary certificate; otherwise (or when no further good prime is found) Null.";
generalTorsionScreen[ctx_Association, mds_List, c_List, N_Integer] := Module[{md3, p3, o3},
  If[N <= 1, Return[Null, Module]];
  md3 = catchTrager[generalGoodPrimes[ctx, 1, Max[#["p"] & /@ mds]]];
  If[tragerFailQ[md3], If[tragerRetryableQ[md3], Return[Null, Module], Throw[md3, "TragerFail"]]];
  md3 = First[md3]; p3 = md3["p"];
  (* without the class number at p3: o3 | N iff N cl = 0, and then the
     prime-to-p3 parts agree iff (N/l) cl != 0 for every prime l != p3 of N *)
  If[!IntegerQ[md3["h"]],
    Module[{cl = jacWithGenerators[md3["F"], md3["Bp"], generalClassModP[md3, c]], ok},
      ok = jacZeroQ[generalClassTimes[md3, cl, N]] &&
        AllTrue[DeleteCases[First /@ FactorInteger[N], p3], !jacZeroQ[generalClassTimes[md3, cl, N/#]] &];
      If[!ok,
        throwNonElementary["residue divisor of infinite order: its only possible order " <> ToString[N] <>
          " is refuted modulo " <> ToString[p3], <|"N" -> N, "Prime" -> p3|>]];
      Return[Null, Module]]];
  o3 = generalOrderModP[md3, c];
  If[Mod[N, o3] =!= 0 || o3/pPart[o3, p3] =!= N/pPart[N, p3],
    throwNonElementary["residue divisor of infinite order: its only possible order " <> ToString[N] <>
      " is refuted modulo " <> ToString[p3], <|"N" -> N, "Order" -> o3, "Prime" -> p3|>]]];

generalTorsionOrder::usage = "generalTorsionOrder[ctx, mds, c] is the only possible order N of the residue divisor Sum_i c_i delta_i, from its orders modulo the two good primes of mds ([T] Ch 6 Sec 3): N = n0 p^v_p(o_q) q^v_q(o_p) when the prime-to-pq parts n0 of o_p and o_q agree; otherwise a NonElementary certificate (the divisor has infinite order).";
generalTorsionOrder[ctx_Association, mds_List, c_List] := Module[{p, q, op, oq, n0p, n0q},
  {p, q} = #["p"] & /@ mds;
  op = generalOrderModP[mds[[1]], c];
  (* the second prime without its class number: only n0q and the p-part of
     o_q are read (generalOrderModPGiven); the same N or the same certificate *)
  If[!IntegerQ[mds[[2]]["h"]],
    Module[{gv = generalOrderModPGiven[mds[[2]], c, op, p]},
      n0p = op/(pPart[op, p] pPart[op, q]);
      If[gv[[1]] =!= n0p,
        throwNonElementary["residue divisor of infinite order: its orders modulo " <> ToString[p] <> " and " <>
          ToString[q] <> " disagree", <|"Orders" -> {op, "prime-to-" <> ToString[p q] <> " part differs"}, "Primes" -> {p, q}|>]];
      Return[n0p gv[[2]] pPart[op, q], Module]]];
  oq = generalOrderModP[mds[[2]], c];
  n0p = op/(pPart[op, p] pPart[op, q]);
  n0q = oq/(pPart[oq, p] pPart[oq, q]);
  If[n0p =!= n0q,
    throwNonElementary["residue divisor of infinite order: its orders modulo " <> ToString[p] <> " and " <>
      ToString[q] <> " disagree", <|"Orders" -> {op, oq}, "Primes" -> {p, q}|>]];
  tragerVerbose[1, "torsion order (general, two-prime certificate)", "order mod p" -> {p, op}, "order mod q" -> {q, oq},
    "N" -> n0p pPart[oq, p] pPart[op, q]];
  n0p pPart[oq, p] pPart[op, q]];
