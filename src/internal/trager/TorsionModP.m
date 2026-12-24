(* ::Package:: *)

(* ========================================================================== *)
(* TorsionModP.m -- the order of a divisor class by reduction modulo two      *)
(*                  primes, [T] Ch 6 Sec 2-3 pp.66-70; [B] p.19.               *)
(*                                                                            *)
(* On a curve of positive genus a degree-0 divisor delta need not be          *)
(* principal; the integral is elementary only if N delta is principal for    *)
(* some N >= 1 (delta is a torsion point of the Jacobian).  Trager bounds N   *)
(* by reduction modulo a prime p of good reduction:                           *)
(*                                                                            *)
(*   * over GF(p) the divisor class group of degree 0 is finite, of order at  *)
(*     most (1 + Sqrt[p])^(2 genus) (Weil), so the order o_p of the reduced    *)
(*     class is found by trying M = 1, 2, ...;                                *)
(*   * reduction is injective on classes of order prime to p ([T] Theorem     *)
(*     p.67): if delta has order N = n0 p^a q^b (n0 prime to p q) then         *)
(*     o_p = n0 q^b p^a' and o_q = n0 p^a q^b' with a' <= a, b' <= b.          *)
(*                                                                            *)
(* Hence, with two good primes p and q: if the prime-to-pq parts of o_p and   *)
(* o_q differ, delta has infinite order and the integral is not elementary;   *)
(* otherwise the only possible order is N = n0 p^v_p(o_q) q^v_q(o_p), and ONE *)
(* principality test of N delta over the residue field decides.               *)
(*                                                                            *)
(* Good reduction ([T] pp.66-69), checked here for the data of one component  *)
(* (curve Y^m = G, divisors built from N, E', Bp and the residues):           *)
(*   p does not divide m or any denominator; the squarefree part of G stays   *)
(*   squarefree of the same degree (so the multiplicity pattern, the integral *)
(*   basis and the genus are preserved); Bp stays squarefree and prime to G   *)
(*   and E'; the minimal polynomial of the residue-field generator has a       *)
(*   simple root rho modulo p (so K maps to GF(p)); the residues map to        *)
(*   distinct nonzero elements of GF(p).                                      *)
(* The reduced class arithmetic mod p also needs a frame (Jacobian.m): the    *)
(* image of the characteristic-0 root alpha, else the single place at        *)
(* infinity when gcd(deg G, m) = 1 (present at every good prime: Combot      *)
(* 2021's base point), else a root of G mod p of multiplicity prime to m.    *)
(* ========================================================================== *)

pPart::usage = "pPart[n, p] is the largest power of the prime p dividing the positive integer n.";
pPart[n_Integer, p_Integer] := p^IntegerExponent[n, p];

weilBound::usage = "weilBound[p, g] is an exact integer upper bound for the order of the divisor class group of degree 0 of a curve of genus g over GF(p): (2 + Floor[Sqrt[p]])^(2 g) >= (1 + Sqrt[p])^(2 g) (Weil). Exact, so it is right for every genus: the machine-real form overflowed int64 at genus 7.";
weilBound[p_Integer, g_Integer] := (2 + Floor[Sqrt[p]])^(2 g);

denominatorsPrimeToQ::usage = "denominatorsPrimeToQ[expr, p] is True when no rational number occurring in expr has a denominator divisible by p.";
denominatorsPrimeToQ[expr_, p_Integer] :=
  AllTrue[Join[Cases[{expr}, r_Rational :> Denominator[r], {0, Infinity}],
      (* a Gaussian rational is an atom: look inside it *)
      Cases[{expr}, Complex[a_, b_] :> Denominator[{a, b}], {0, Infinity}] // Flatten],
    Mod[#, p] =!= 0 &] &&
  (* a constant denominator with radicals (1/(3 - Sqrt[2]), norm 7) must not
     vanish at the chosen degree-1 prime (review of 4.3b) *)
  (tragerAlgConstants === {} || gfConstRoot[p] === None ||
   AllTrue[DeleteDuplicates[Cases[{expr}, Power[b_, k_Integer] /; k < 0 && NumericQ[b] &&
       !FreeQ[b, (_Power | _Root)?tragerConstAtomQ] :> b, {0, Infinity}]],
     Quiet[Check[gfMod[#, p], 0]] =!= 0 &]);

nonzeroModQ::usage = "nonzeroModQ[c, p] is True when the rational number c is nonzero modulo p (p-integral by assumption).";
nonzeroModQ[c_, p_Integer] := gfMod[c, p] =!= 0;

goodPrimeInvariants::usage = "goodPrimeInvariants[ctx] is the characteristic-0 data goodPrime tests at every prime: <|\"data\" -> the expressions whose denominators must be prime to p, \"nonzero\" -> the integers / rationals that must be nonzero mod p (leading coefficients of G and Bp, the discriminant of Gs Bp with Gs the squarefree part of G, the resultant of Bp and Ep), \"discMu\" -> the discriminant of the residue field's minimal polynomial (1 over Q)|>. Computed once per component (cached on the data), not once per prime: the search tries ~100 primes on a cube-root curve over Q(w) (cM-4-306).";
goodPrimeInvariants[ctx_Association] := Module[
  {B = ctx["B"], F = ctx["F"], x, G, Bp = ctx["Bp"], Ep = ctx["Ep"], key, Gs, r},
  x = B["x"]; G = B["G"];
  key = Hash[{G, Bp, Ep, ctx["N"], ctx["residues"], Lookup[ctx, "facs", {}], If[F["Type"] === "NF", F["mu"], 0]}];
  r = Lookup[$goodPrimeInvariants, key, None];
  If[r =!= None, Return[r, Module]];
  Gs = Together[G/PolynomialGCD[G, D[G, x]]];
  r = <|"data" -> {G, ctx["N"], Ep, Bp, ctx["residues"], Lookup[ctx, "facs", {}], If[F["Type"] === "NF", F["mu"], 0]},
    "nonzero" -> {Coefficient[G, x, Exponent[G, x]], Coefficient[Bp, x, Exponent[Bp, x]],
                  Discriminant[Expand[Gs Bp], x], Resultant[Bp, Ep, x]},
    "discMu" -> If[F["Type"] === "NF", Discriminant[F["mu"], F["t"]], 1]|>;
  If[Length[$goodPrimeInvariants] > 64, $goodPrimeInvariants = <||>];
  $goodPrimeInvariants[key] = r;
  r];
$goodPrimeInvariants = <||>;

goodPrimeWhy::usage = "goodPrimeWhy is the reason of the last None returned by goodPrime, in the words of generalModPWhy: \"bound\" (p divides m), \"constant\" or \"residue\" (no degree-1 prime of the constant or the residue field), \"B\" (one of the finite conditions: a denominator, a leading coefficient, a discriminant, residues that collide or vanish), \"genus\", \"frame\" (G has no root mod p of multiplicity prime to m, or it meets the reference point).";
goodPrimeWhy = None;
radicalPrimeNone::usage = "radicalPrimeNone[why] records why in goodPrimeWhy and is None (goodPrime's failure value).";
radicalPrimeNone[why_String] := (goodPrimeWhy = why; None);

goodPrime::usage = "goodPrime[ctx, p] tests the prime p for good reduction of the component data ctx (keys \"B\", \"genus\", \"F\", \"residues\", \"N\", \"Ep\", \"Bp\"; an optional \"goodQ\" -> Function[{p, rho}, ...] adds the caller's own conditions). It returns <|\"p\" -> p, \"rho\" -> rho, \"a\" -> a|> (rho the image of the residue-field generator, None over Q; a the centre of the reduced frame mod p: the image of ctx[\"alpha\"] when given, else Infinity when gcd(deg G, m) = 1 (infinityFrameQ), else a root of G mod p of multiplicity prime to m) or None.";
goodPrime[ctx_Association, p_Integer] := Module[
  {B = ctx["B"], x, m, G, Bp = ctx["Bp"], Ep = ctx["Ep"], F = ctx["F"], rho = None, lin, rhos, alphas, a, inv},
  x = B["x"]; m = B["m"]; G = B["G"];
  If[Mod[m, p] === 0, Return[radicalPrimeNone["bound"]]];
  (* constant field Q(i) (Phase 4.1b): reduction needs a prime of Z[i] of
     degree 1, p = 1 mod 4; I maps to gfSqrtMinusOne[p] in gfMod *)
  If[TrueQ[tragerConstantI] && Mod[p, 4] =!= 1, Return[radicalPrimeNone["constant"]]];
  (* radical constants (Phase 4.3b): p needs a prime of degree 1 of the
     constant field (gfConstRoot), through which gfMod reduces them *)
  If[tragerAlgConstants =!= {} && gfConstRoot[p] === None, Return[radicalPrimeNone["constant"]]];
  inv = goodPrimeInvariants[ctx];
  If[!denominatorsPrimeToQ[inv["data"], p], Return[radicalPrimeNone["B"]]];
  (* the residue field needs a prime of degree 1 over p: the commonest reason a
     prime fails, so it is tested before the discriminants *)
  If[F["Type"] === "NF",
    If[!nonzeroModQ[inv["discMu"], p], Return[radicalPrimeNone["B"]]];
    lin = Select[FactorList[gfMod[F["mu"], p], Modulus -> p], Exponent[#[[1]], F["t"]] === 1 &];
    If[lin === {}, Return[radicalPrimeNone["residue"]]]];
  If[!AllTrue[inv["nonzero"], nonzeroModQ[#, p] &], Return[radicalPrimeNone["B"]]];
  If[curveGenus[m, G, x, p] =!= ctx["genus"], Return[radicalPrimeNone["genus"]]];
  If[F["Type"] === "NF",
    rhos = gfMod[-Coefficient[#[[1]], F["t"], 0] PowerMod[Coefficient[#[[1]], F["t"], 1], -1, p], p] & /@ lin;
    (* a field containing i ("I" -> rep(t)): t -> rho must send i where gfMod
       sends the literal I, rep(rho) = gfSqrtMinusOne[p], or the data would be
       reduced by two different homomorphisms (the conjugate prime) *)
    If[KeyExistsQ[F, "I"],
      rhos = Select[rhos, gfMod[F["I"] /. F["t"] -> #, p] === gfImageI[p] &]];
    (* the same for the radical constants of a residue field that contains
       them: rep_c(rho) must be the image gfMod gives the literal c *)
    If[KeyExistsQ[F, "consts"],
      rhos = Select[rhos, Function[r0, AllTrue[F["consts"],
        gfMod[#[[2]] /. F["t"] -> r0, p] === gfConstImage[#[[1]], p] &]]]];
    If[rhos === {}, Return[radicalPrimeNone["residue"]]];
    rho = First[rhos]];
  alphas = reduceResidue[F, #, p, rho] & /@ ctx["residues"];
  If[MemberQ[alphas, 0] || !DuplicateFreeQ[alphas], Return[radicalPrimeNone["B"]]];
  (* a caller's further good-reduction conditions (Bronstein's special places,
     Specialize.m brSpecialTorsionOrder): goodQ[p, rho] *)
  If[KeyExistsQ[ctx, "goodQ"] && !TrueQ[ctx["goodQ"][p, rho]], Return[radicalPrimeNone["B"]]];
  (* With the residue polynomial at hand, require it to stay squarefree with  *)
  (* no zero root mod p: then NO two residues (of any factor) collide, which  *)
  (* the per-orbit construction needs (its ctx lists only its own residue).   *)
  If[KeyExistsQ[ctx, "R"] && ctx["R"] =!= 1,
    If[!denominatorsPrimeToQ[ctx["R"], p] ||
       !nonzeroModQ[Discriminant[ctx["R"], ctx["Z"]], p] ||
       !nonzeroModQ[ctx["R"] /. ctx["Z"] -> 0, p], Return[radicalPrimeNone["B"]]]];
  (* The reduced class arithmetic (Jacobian.m) needs a root a of G mod p of   *)
  (* multiplicity prime to m -- the image of the characteristic-0 frame root  *)
  (* when there is one, so that P reduces to P.  The ordinary point c of an   *)
  (* R0 reference must stay ordinary.                                         *)
  (* Without a characteristic-0 root, and gcd(deg G, m) = 1, the place at    *)
  (* infinity is the frame (Jacobian.m, "Frame at infinity"): deg G is kept   *)
  (* mod p (its leading coefficient is among "nonzero"), so it is a frame at  *)
  (* EVERY good prime.  A spec's "Pinf" term names the place over alpha, so   *)
  (* with alpha the frame stays there.                                        *)
  a = Which[
    KeyExistsQ[ctx, "alpha"] && ctx["alpha"] =!= None,
      (* alpha may lie in the residue field (a root of G over Q(gamma, a):
         the factored-logand frame, FactoredLogands.m): reduced by t -> rho *)
      With[{ab = reduceResidue[F, ctx["alpha"], p, rho]},
        If[GCD[rootMultiplicity[fieldGF[p], G, ab, x], m] === 1, ab, None]],
    infinityFrameQ[fieldQ[], G, m, x], Infinity,
    True, First[Join[frameRoots[fieldGF[p], G, m, x], {None}]]];
  If[a === None, Return[radicalPrimeNone["frame"]]];
  If[KeyExistsQ[ctx, "refc"] && ctx["refc"] =!= None,
    If[!nonzeroModQ[G /. x -> ctx["refc"], p] || !nonzeroModQ[ctx["E"] /. x -> ctx["refc"], p] ||
       (a =!= Infinity && gfMod[a - ctx["refc"], p] === 0), Return[radicalPrimeNone["frame"]]]];
  (* the ordinary place (a0, y0) of a "Pt" reference stays an ordinary place *)
  (* off the residue places and the frame centre                             *)
  If[KeyExistsQ[ctx, "refpt"] && ctx["refpt"] =!= None,
    With[{a0 = ctx["refpt"][[1]], y0 = ctx["refpt"][[2]]},
      If[!denominatorsPrimeToQ[{a0, y0}, p] || !nonzeroModQ[y0, p] || !nonzeroModQ[G /. x -> a0, p] ||
         !nonzeroModQ[ctx["E"] /. x -> a0, p] || (a =!= Infinity && gfMod[a - a0, p] === 0),
        Return[radicalPrimeNone["frame"]]]]];
  <|"p" -> p, "rho" -> rho, "a" -> a|>];

reduceResidue::usage = "reduceResidue[F, a, p, rho] maps the element a of the residue field F to GF(p), sending the generator t to rho.";
reduceResidue[F_Association, a_, p_Integer, rho_] :=
  gfMod[If[F["Type"] === "NF", kc[F, a] /. F["t"] -> rho, a], p];

residueDivisorDegrees::usage = "residueDivisorDegrees[ctx] is the list of the degrees of the residue divisors Delta(alpha_i) of the component ctx, alpha_i its residues: the numbers of places of the remainder with that residue, as the norm degree of the ideal of Delta(alpha_i) (divisorIdeal) over the residue field.";
residueDivisorDegrees[ctx_Association] := Table[
  idealNormDegree[ctx["F"], ctx["B"], divisorIdeal[ctx["F"], ctx["B"], {a}, {1}, ctx["N"], ctx["Ep"], ctx["Bp"]]],
  {a, ctx["residues"]}];

orderModP::usage = "orderModP[ctx, b, gp] is the order of the class of the divisor Sum_i b_i Delta(alpha_i) of the component ctx after reduction at the good prime gp = <|\"p\" -> p, \"rho\" -> rho|>: the least M >= 1 with M delta principal over GF(p). An internal error past the Weil bound (1 + Sqrt[p])^(2 genus), which bounds the order (no other limit).";
Trager`OrderModP::coeffs = "The coefficients `1` must be a list of `2` integers, one for each residue of the component.";
Trager`OrderModP::degree = "The divisor with the coefficients `1` has degree `2`; only a divisor of degree 0 has a class whose order can be computed (the residue divisors have the degrees `3`).";
orderModP[ctx_Association, b_List, gp_Association] /; !MatchQ[b, {__Integer}] || Length[b] =!= Length[ctx["residues"]] :=
  (Message[Trager`OrderModP::coeffs, b, Length[ctx["residues"]]]; $Failed);
orderModP[ctx_Association, b_List, gp_Association] /; residueDivisorDegrees[ctx].b =!= 0 :=
  (Message[Trager`OrderModP::degree, b, residueDivisorDegrees[ctx].b, residueDivisorDegrees[ctx]]; $Failed);
orderModP[ctx_Association, b_List, gp_Association] :=
  orderModPSpec[ctx, <|"res" -> ctx["residues"], "b" -> b, "ref" -> None|>, withFrameRoot[ctx, gp]];

withFrameRoot::usage = "withFrameRoot[ctx, gp] adds a frame centre to a good-prime record that lacks one.";
withFrameRoot[ctx_Association, gp_Association] := Module[{rts},
  If[KeyExistsQ[gp, "a"] && gp["a"] =!= None, Return[gp]];
  rts = frameRoots[fieldGF[gp["p"]], ctx["B"]["G"], ctx["B"]["m"], ctx["B"]["x"]];
  (* goodPrime accepts a prime only with a frame centre (its usage), and the
     tests pass such records: no frame root is an internal inconsistency *)
  If[rts === {}, throwInternal["frameRootMissing", <|"p" -> gp["p"]|>]];
  Join[gp, <|"a" -> First[rts]|>]];

residueCombinationBuilder::usage = "residueCombinationBuilder[ctx, b] is the ideal builder (see orderModPWith) of the divisor Sum_i b_i Delta(alpha_i): a function of (F, B, red) returning the product of the residue ideals over F, every residue-field element and polynomial passed through red first.";
residueCombinationBuilder[ctx_Association, b_List] := Function[{Fx, Bx, red},
  divisorIdeal[Fx, Bx, red /@ ctx["residues"], b, red[ctx["N"]], red[ctx["Ep"]], red[ctx["Bp"]]]];

orderModPWith::usage = "orderModPWith[ctx, mk, gp] is the order over GF(p) of the divisor class whose ideal mk[F, B, red] builds: mk is called with the field GF(p), the reduced basis, and the reduction map red (residue-field generator -> rho, coefficients mod p). Same (theorem-only) bound as orderModP.";
orderModPWith[ctx_Association, mk_, gp_Association] := Module[
  {p = gp["p"], Fp, Bm, red, I, J, weil, M = 1},
  Fp = fieldGF[p]; Bm = basisMod[ctx["B"], p];
  red = Function[e, reduceResidue[ctx["F"], e, p, gp["rho"]]];
  I = mk[Fp, Bm, red];
  weil = weilBound[p, ctx["genus"]];
  J = I;
  While[!principalQ[Fp, Bm, J],
    M++;
    If[M > weil, throwInternal["TorsionBeyondWeilBound", <|"p" -> p, "Bound" -> weil|>]];
    J = idealTimes[Fp, Bm, J, I]];
  M];

goodPrimes::usage = "goodPrimes[ctx, k] is a list of k distinct good primes (as goodPrime records) for the component ctx, smallest first. It ends: every condition goodPrime tests fails at finitely many primes (divisors of fixed nonzero numbers) or holds on a set of primes of positive density (a degree-1 prime of the constant field and of the residue field above it: Chebotarev), once every datum is reduced by the one homomorphism gfConstRoot fixes (canonical constant field, gfMod reducing every element of it). tragerOption[\"GoodPrimeSearchMax\"] primes without k good ones is therefore an invariant failure (internal goodPrimeSearchBound), never an endless loop.";
tragerOption["GoodPrimeSearchMax"] = 20000;
goodPrimes[ctx_Association, k_Integer] := Module[{found = {}, p = 2, gp, tried = 0},
  (* goodPrime requires a frame centre: a root of G mod p of multiplicity
     prime to m.  At a prime of good reduction the irreducible factors of G
     stay coprime and squarefree, so each root mod p has the multiplicity of
     its factor in characteristic 0: when NO factor of G has a multiplicity
     prime to m (Y^6 = (1 + x)^3 (a + x^3)^4, the compositum of a square and
     a cube root: R6-D04a) only bad primes could have one, the search can
     never end, and reduction modulo p decides nothing on this model -- a
     decline (no verdict), not the internal goodPrimeSearchBound after
     20000 primes *)
  If[KeyExistsQ[ctx, "B"] && AssociationQ[ctx["B"]] && IntegerQ[ctx["B"]["m"]] &&
     !(Lookup[ctx, "alpha", None] === None && infinityFrameQ[fieldQ[], ctx["B"]["G"], ctx["B"]["m"], ctx["B"]["x"]]) &&
     !AnyTrue[tragerFactorList[ctx["B"]["G"]],
       !FreeQ[#[[1]], ctx["B"]["x"]] && GCD[#[[2]], ctx["B"]["m"]] === 1 &],
    throwDecline["torsion by reduction: no factor of G has a multiplicity prime to m, so no prime of good reduction has a frame centre",
      <|"m" -> ctx["B"]["m"], "G" -> ctx["B"]["G"]|>]];
  (* Reduction mod p is defined here for data over Q or a number field Q(t)/mu.
     A literal I (the constant field Q(i), Bronstein Phase 4.1) has no image
     modulo p = 3 mod 4 and gfMod would reduce it meaninglessly -- a false
     "orders disagree" certificate.  Until I is mapped to a square root of -1
     mod p, such data is refused, never reduced. *)

  (* All but finitely many primes have good reduction except for the root   *)
  (* conditions on the constant and residue fields, which a positive        *)
  (* density of primes meets (Chebotarev): the search ends.  The bound is    *)
  (* defensive: reaching it means some datum is not reduced by the one      *)
  (* homomorphism (a bug), reported as such instead of looping forever.     *)
  While[Length[found] < k,
    If[++tried > tragerOption["GoodPrimeSearchMax"],
      throwInternal["goodPrimeSearchBound", <|"primesTried" -> tried - 1, "lastPrime" -> p, "found" -> Length[found]|>]];
    p = NextPrime[p];
    gp = goodPrime[ctx, p];
    (* the public log, shared with the general engine (Trager`$GoodPrimeLog) *)
    If[ListQ[Trager`$GoodPrimeLog], AppendTo[Trager`$GoodPrimeLog, {p, If[gp === None, goodPrimeWhy, "good"]}]];
    tragerVerbose[2, "goodPrime " <> ToString[p], If[gp === None, "bad reduction (skipped)", "good"]];
    If[gp =!= None, AppendTo[found, gp]]];
  found];

torsionOrder::usage = "torsionOrder[ctx, b] is the only possible order N of the divisor class delta = Sum_i b_i Delta(alpha_i) of the component ctx, from its orders modulo two good primes ([T] Ch 6 Sec 3). It throws a NonElementary certificate when the prime-to-pq parts of the two orders differ (delta has infinite order). The caller must still test N delta for principality over the residue field: if that fails, delta has infinite order too.";
torsionOrder[ctx_Association, b_List] := torsionOrderSpec[ctx, <|"res" -> ctx["residues"], "b" -> b, "ref" -> None|>];

torsionOrderWith::usage = "torsionOrderWith[ctx, mk] is torsionOrder for the divisor whose ideal the builder mk constructs (see orderModPWith). Over Q or a number field only: with symbolic parameters the caller specialises them first (an Internal error otherwise).";
torsionOrderWith[ctx_Association, mk_] := Module[{gps, p, q, op, oq, n0p, n0q},
  If[ctx["genus"] === 0, Return[1]];
  (* a caller-built divisor over Q(params) is specialised by the caller first
     (brSpecialTorsionOrder, Phase 4.4): reduction mod p of a parameter would
     read it as a variable *)
  If[tragerParams =!= {}, throwInternal["parameterTorsionWith", <|"params" -> tragerParams|>]];
  gps = goodPrimes[ctx, 2];
  {p, q} = #["p"] & /@ gps;
  op = orderModPWith[ctx, mk, gps[[1]]];
  oq = orderModPWith[ctx, mk, gps[[2]]];
  n0p = op/(pPart[op, p] pPart[op, q]);
  n0q = oq/(pPart[oq, p] pPart[oq, q]);
  If[n0p =!= n0q,
    throwNonElementary["residue divisor of infinite order: its orders modulo " <>
      ToString[p] <> " and " <> ToString[q] <> " disagree",
      <|"Orders" -> {op, oq}, "Primes" -> {p, q}|>]];
  n0p pPart[oq, p] pPart[op, q]];

(* -------------------------------------------------------------------------- *)
(* Divisor specs and the reduced-class order search.                          *)
(*                                                                            *)
(* A divisor of the component is described independently of the frame by a  *)
(* spec <|"res" -> {alpha_i}, "b" -> {b_i}, "ref" -> ref|>:                   *)
(*     Sum_i b_i Delta(alpha_i) + (reference term),                           *)
(* with ref None, {"Pinf", n} (n times the place over the characteristic-0    *)
(* frame root ctx["alpha"]), {"R0", c, n} (n times the m places over the      *)
(* ordinary point x = c) or {"Pt", {a0, y0}, n} (n times the one place       *)
(* (a0, y0), y0^m = G(a0) != 0, a0 and y0 rational: the place of a one-point *)
(* model, GroebnerLogPart.m; ctx["refpt"] -> {a0, y0} for goodPrime).  specFrameIdeal builds J = I(-D_fin) and the        *)
(* coefficient of P in a reduced frame; specIdealX builds I(D) in the working *)
(* frame (no Pinf term).                                                      *)
(* -------------------------------------------------------------------------- *)

specDivisorIdeal::usage = "specDivisorIdeal[F, B, spec, red, sgn, N, Ep, Bp] is the ideal of sgn times the finite part of the divisor spec: Sum_i b_i Delta(alpha_i) for a spec with \"res\" (divisorIdeal), or Sum_k b_k Delta(f_k) for a spec with \"facs\" -> {f_k} and \"Z\" (factorDivisorIdeal: Delta(f) is the divisor of the places whose residue is a root of the polynomial f(Z)). The residues or the factors' coefficients pass through red first.";
specDivisorIdeal[F_Association, B_Association, spec_Association, red_, sgn_Integer, N_, Ep_, Bp_] :=
  If[KeyExistsQ[spec, "facs"],
    factorDivisorIdeal[F, B, red /@ spec["facs"], sgn spec["b"], N, Ep, Bp, spec["Z"]],
    divisorIdeal[F, B, red /@ spec["res"], sgn spec["b"], N, Ep, Bp]];

factorIdeal::usage = "factorIdeal[F, B, f, N, Ep, Bp, Z] is the ideal of Delta(f), the divisor of the places of the remainder (N/E) Y dx whose residue is a root of the squarefree polynomial f(Z) over F (all residues distinct): generated by Bp and h_f = Ep^d f(N Y/Ep) = lc(f) Prod_{f(a)=0} (N Y - a Ep), d = deg f. At a place P over a root of Bp (ord_P Bp = 1) with residue a0, only the factor N Y - a0 Ep vanishes, and min(ord_P h_f, ord_P Bp) = 1 exactly when f(a0) = 0 (the argument of residueIdealGeneric, [T] p.60); away from Bp the generator Bp is a unit. Y^i = G^q d_r w_r (i = q m + r) puts h_f on the basis.";
factorIdeal[F_Association, B_Association, f_, N_, Ep_, Bp_, Z_Symbol] := Module[
  {m = B["m"], d = Exponent[f, Z], coords},
  coords = Table[
    kc[F, Sum[Coefficient[f, Z, i] N^i Ep^(d - i) B["G"]^Quotient[i, m], {i, r, d, m}] B["d"][[r + 1]]],
    {r, 0, m - 1}];
  idealFromGenerators[F, B, {PadRight[{kc[F, Bp]}, m], coords}]];

factorDivisorIdeal::usage = "factorDivisorIdeal[F, B, facs, b, N, Ep, Bp, Z] is the ideal of Sum_k b_k Delta(f_k) (factorIdeal; b_k integers of either sign).";
factorDivisorIdeal[F_Association, B_Association, facs_List, b_List, N_, Ep_, Bp_, Z_Symbol] := Module[{I = idealUnit[B]},
  Do[If[b[[k]] =!= 0,
      I = idealTimes[F, B, I, idealPower[F, B, factorIdeal[F, B, facs[[k]], N, Ep, Bp, Z], b[[k]]]]],
    {k, Length[facs]}];
  I];

specFrameIdeal::usage = "specFrameIdeal[F, fr, spec, red] is {J, n} for the divisor spec in the reduced frame fr over F: J = I(-D_fin) (the residues and the reference point passed through red) and n the coefficient of the frame's place P (the Pinf term). An R0 term at x = c is the divisor of the polynomial (a - c) t + 1 in the frame (t - c in the frame at infinity).";
specFrameIdeal[F_Association, fr_Association, spec_Association, red_] := Module[
  {Bt = fr["B"], t = fr["t"], J, n = 0, ref = spec["ref"], poly, e},
  J = specDivisorIdeal[F, Bt, spec, red, -1, fr["N"], fr["Ep"], fr["Bp"]];
  Which[
    ref === None, Null,
    ref[[1]] === "Pinf", n = ref[[2]],
    ref[[1]] === "Pt",
      (* the ordinary place (a0, y0) in the frame, x = a + 1/t, Yt = t^k Y  *)
      (* (t = x, Yt = Y at infinity): t0 and Yt0 = t0^k y0, and its ideal   *)
      (* <t - t0, Yt - Yt0> (the basis is a power basis at an ordinary     *)
      (* point: d_1(t0) != 0).  J = I(-D) gains I(P)^(-n).                 *)
      If[ref[[3]] =!= 0,
        Module[{a0 = red[ref[[2, 1]]], y0 = red[ref[[2, 2]]], t0, yt0, IP},
          t0 = If[fr["a"] === Infinity, a0, kc[F, kInv[F, kc[F, a0 - fr["a"]]]]];
          yt0 = kc[F, y0 t0^fr["k"]];
          IP = idealFromGenerators[F, Bt, {PadRight[{kc[F, t - t0]}, Bt["m"]],
            PadRight[{kc[F, -yt0], Bt["d"][[2]]}, Bt["m"]]}];
          J = idealTimes[F, Bt, J, idealPower[F, Bt, IP, -ref[[3]]]]]],
    ref[[1]] === "R0",
      (* x - c in the frame: ((a - c) t + 1)/t, or t - c at infinity *)
      poly = If[fr["a"] === Infinity, kc[F, t - red[ref[[2]]]], kc[F, (fr["a"] - red[ref[[2]]]) t + 1]];
      e = -ref[[3]];
      J = If[e >= 0,
        idealTimesGenerators[F, Bt, J, {{PadRight[{kc[F, poly^e]}, Bt["m"]]}, 1}],
        idealReduce[F, Bt, <|"M" -> J["M"], "den" -> kMonic[F, kc[F, J["den"] poly^(-e)], t]|>]]];
  {J, n}];

(* Reduced classes of a spec with large coefficients.  A trace functional    *)
(* (traceCertificateAt) gives coefficients b_k of size ~ the height of the    *)
(* residues (hundreds on the 3-torsion integrand of TRAGER_PLAN.md, "Fast     *)
(* ideal and divisor arithmetic"), and specFrameIdeal forms the ideal of      *)
(* Sum_k b_k Delta(f_k) before any reduction: an ideal power of degree        *)
(* |b_k| deg Delta(f_k), whose Hermite forms over GF(p)[t] grow with b_k (one *)
(* such power did not finish in 100 s).  The class map is a homomorphism, so  *)
(*   [D] = Sum_k b_k [Delta_k - d_k P] + [D_0 - d_0 P],                       *)
(* d_k = deg Delta_k and D_0 the reference term (with its P coefficient):     *)
(* each b_k [Delta_k - d_k P] by doubling and adding reduced classes          *)
(* (jacMultiple), O(log |b_k|) additions of classes of degree <= genus.  The  *)
(* reduced representative in the radical frame (one place P of degree 1 over  *)
(* t = infinity) is unique, so the class -- and every order, key and zero     *)
(* test read from it -- is the class of the direct construction exactly.      *)
specFrameClass::usage = "specFrameClass[F, fr, spec, red] is the reduced class (jacClass, untracked) of the divisor spec in the reduced frame fr over F. With tragerOption[\"ReducedSpecClass\"] and a coefficient of absolute value above 2, it is assembled as Sum_k b_k [Delta_k - d_k P] + [D_0 - d_0 P] from the classes of the single residue (or factor) divisors Delta_k and of the reference term D_0 by reduced doubling and adding, instead of reducing the ideal of the whole divisor; the same class (unique reduced representative). Otherwise jacClass of specFrameIdeal.";
specFrameClass[F_Association, fr_Association, spec_Association, red_] := Module[
  {Bt = fr["B"], b = spec["b"], Jn, piece, cls = {}, c0, dsum = 0, J0, n0, acc},
  If[!TrueQ[tragerOption["ReducedSpecClass"]] || Max[Abs[b]] <= 2,
    Jn = specFrameIdeal[F, fr, spec, red];
    Return[jacClass[F, Bt, Jn[[1]], Jn[[2]]], Module]];
  Do[
    If[b[[k]] =!= 0,
      (* sign(b_k) Delta_k alone: J = I(-sign Delta_k), degree -normdeg J *)
      piece = specFrameIdeal[F, fr, Join[spec, <|"b" -> Sign[b[[k]]] UnitVector[Length[b], k], "ref" -> None|>], red];
      With[{nd = idealNormDegree[F, Bt, piece[[1]]]},
        dsum += Abs[b[[k]]] (-nd);
        AppendTo[cls, {jacClass[F, Bt, piece[[1]], nd], Abs[b[[k]]]}]]],
    {k, Length[b]}];
  (* the reference term with its P coefficient *)
  {J0, n0} = specFrameIdeal[F, fr, Join[spec, <|"b" -> 0 b|>], red];
  With[{d0 = -idealNormDegree[F, Bt, J0]},
    If[dsum + d0 + n0 =!= 0, throwInternal["specFrameClassDegree", <|"deg" -> dsum + d0 + n0|>]];
    c0 = If[d0 === 0 && J0["M"] === IdentityMatrix[Bt["m"]] && J0["den"] === 1, None, jacClass[F, Bt, J0, -d0]]];
  acc = c0;
  Do[
    With[{ck = If[cl[[2]] === 1, cl[[1]], jacMultiple[F, Bt, cl[[1]], cl[[2]]]]},
      acc = If[acc === None, ck, jacAdd[F, Bt, acc, ck]]],
    {cl, cls}];
  If[acc === None, jacClass[F, Bt, idealUnit[Bt], 0], acc]];

specIdealX::usage = "specIdealX[ctx, spec] is the ideal I(D) of the divisor spec in the working frame over the residue field ctx[\"F\"]; a Pinf term is the place over x = ctx[\"alpha\"], a finite place here (placeIdealAt).";

placeIdealAt::usage = "placeIdealAt[F, B, a] is the prime ideal of the single (totally ramified) place over x = a, a root of G of multiplicity e prime to m: generated by x - a and the uniformiser Y^s/(x - a)^r with s e - r m = 1 (0 < s < m), which is integral since Floor[s e/m] = r makes d_s/(x - a)^r a polynomial.";
placeIdealAt[F_Association, B_Association, a_] := Module[{x = B["x"], m = B["m"], e, s0, r0, pi},
  e = rootMultiplicity[F, B["G"], a, x];
  If[e === 0 || GCD[e, m] =!= 1, throwInternal["placeIdealAtNotTotallyRamified"]];
  s0 = SelectFirst[Range[1, m - 1], Mod[# e - 1, m] === 0 &];
  r0 = (s0 e - 1)/m;
  pi = ReplacePart[Table[0, {m}], s0 + 1 -> kExactQuo[F, B["d"][[s0 + 1]], kc[F, (x - a)^r0], x]];
  idealFromGenerators[F, B, {PadRight[{kc[F, x - a]}, m], pi}]];

placeIdealTimes::usage = "placeIdealTimes[F, B, I, a, k] is the product I P^k of the fractional ideal I with the k-th power (any integer k) of the single totally ramified place P over x = a (placeIdealAt), in closed form: with k = q m + e, 0 <= e < m, P^k = (x - a)^q <x - a, pi^e> (pi the uniformiser of placeIdealAt), since P^m = (x - a) O and an ideal containing (x - a) O is the power of P given by its least order at P. One product of I with two generators (idealTimesGenerators), modulo the known determinant (x - a)^k of P^k.";
(* The reference P^(-kappa) of an orbit divisor (specIdealX) was idealPower,
   i.e. idealInverse: m^2 columns of multiplication matrices and their
   Hermite form, then a full idealTimes -- 5-9 s per orbit at m = 30 on
   (x + 1)^(1/30)/x (C03), growing like m^3. *)
placeIdealTimes[F_Association, B_Association, I_Association, a_, k_Integer] := Module[
  {x = B["x"], m = B["m"], q, e, mu, s0, r0, pi, xa, qp},
  q = Floor[k/m]; e = k - q m; qp = Max[q, 0];
  xa = kc[F, x - a];
  If[e > 0,
    mu = rootMultiplicity[F, B["G"], a, x];
    If[mu === 0 || GCD[mu, m] =!= 1, throwInternal["placeIdealAtNotTotallyRamified"]];
    s0 = SelectFirst[Range[1, m - 1], Mod[# mu - 1, m] === 0 &];
    r0 = (s0 mu - 1)/m;
    pi = ReplacePart[Table[0, {m}], s0 + 1 -> kExactQuo[F, B["d"][[s0 + 1]], kc[F, (x - a)^r0], x]]];
  idealTimesGenerators[F, B, I,
    {If[e > 0,
       {PadRight[{kc[F, xa^(qp + 1)]}, m], kc[F, xa^qp #] & /@ afPower[F, B, pi, e]},
       {PadRight[{kc[F, xa^qp]}, m]}],
     kc[F, xa^Max[-q, 0]]},
    kc[F, xa^(qp m + e)]]];
placeIdealPower::usage = "placeIdealPower[F, B, a, k] is P^k, k any integer, for the single totally ramified place P over x = a: placeIdealTimes of the unit ideal (the same ideal as idealPower[F, B, placeIdealAt[F, B, a], k], in closed form).";
placeIdealPower[F_Association, B_Association, a_, k_Integer] := placeIdealTimes[F, B, idealUnit[B], a, k];

specIdealX[ctx_Association, spec_Association] := Module[
  {F = ctx["F"], B = ctx["B"], x, I, ref = spec["ref"], e},
  x = B["x"];
  I = specDivisorIdeal[F, B, spec, Identity, 1, ctx["N"], ctx["Ep"], ctx["Bp"]];
  If[ref =!= None && ref[[1]] === "Pinf" && ref[[2]] =!= 0,
    I = placeIdealTimes[F, B, I, ctx["alpha"], ref[[2]]]];
  If[ref =!= None && ref[[1]] === "R0",
    e = ref[[3]];
    I = If[e >= 0,
      idealTimesGenerators[F, B, I, {{PadRight[{kc[F, (x - ref[[2]])^e]}, B["m"]]}, 1}],
      idealReduce[F, B, <|"M" -> I["M"], "den" -> kMonic[F, kc[F, I["den"] (x - ref[[2]])^(-e)], x]|>]]];
  I];

modPFrame::usage = "modPFrame[ctx, gp] is {frame, red}: the reduced frame over GF(p) of the component ctx at the good prime gp (centre gp[\"a\"]) and the reduction map red.";
modPFrame[ctx_Association, gp_Association] := Module[{p = gp["p"], Fp, red, B = ctx["B"], x, c},
  Fp = fieldGF[p]; x = B["x"];
  red = Function[e, reduceResidue[ctx["F"], e, p, gp["rho"]]];
  c = rc[Fp, red[ctx["N"]]/red[ctx["E"]]];
  {jacFrame[Fp, B["m"], gfMod[B["G"], p], c, x, gp["a"]], red}];

radicalOrderCap::usage = "radicalOrderCap (default Infinity) is the bound past which orderModPSpec's baby-step giant-step search declines with the general-engine marker (torsionOrderSpec sets it to tragerOption[\"RadicalTorsionBudget\"] around a first search at its first prime).";
radicalOrderCap = Infinity;

orderModPSpec::usage = "orderModPSpec[ctx, spec, gp] is the order over GF(p) of the class of the divisor spec, by reduced class arithmetic (Jacobian.m) in the reduced frame at gp (constant cost per class addition): baby-step giant-step with a bound grown geometrically until the order is found, so the cost is O(Sqrt[order]); exceeding the Weil bound (1 + Sqrt[p])^(2 genus) is an internal error. There is no other limit.";
orderModPSpec[ctx_Association, spec_Association, gp_Association] := Module[{fr, red, Fp, Jn, c, weil, bound, r},
  {fr, red} = modPFrame[ctx, gp];
  Fp = fieldGF[gp["p"]];
  c = jacWithGenerators[Fp, fr["B"], specFrameClass[Fp, fr, spec, red]];
  weil = weilBound[gp["p"], ctx["genus"]];
  (* Growing search: baby-step giant-step up to bound, the bound multiplied  *)
  (* by 16 until the order is found.  The work is O(Sqrt[order]) -- the     *)
  (* order, not the Weil bound, which is the theorem's ceiling only: past   *)
  (* it the search is an internal error, never a decline.                   *)
  bound = Min[4096, weil];
  While[True,
    r = catchTrager[jacOrderGens[Fp, fr["B"], c, bound]];
    tragerVerbose[2, "order modulo " <> ToString[gp["p"]] <> " (baby-step giant-step)", "Weil bound" -> weil, "search bound" -> bound,
      "order" -> If[tragerFailQ[r], "beyond the bound", r]];
    If[!tragerFailQ[r], Return[r, Module]];
    If[!tragerRetryableQ[r], Throw[r, "TragerFail"]];
    If[bound >= weil, throwInternal["TorsionBeyondWeilBound", <|"p" -> gp["p"], "Bound" -> weil|>]];
    (* the cap of torsionOrderSpec: the general engine takes over *)
    If[bound >= radicalOrderCap,
      throwDecline["radical torsion: the order search modulo " <> ToString[gp["p"]] <> " is beyond the budget",
        <|"generalFallback" -> True, "p" -> gp["p"], "genus" -> ctx["genus"]|>]];
    bound = Min[16 bound, weil]]];

torsionOrderSpec::usage = "torsionOrderSpec[ctx, spec] is torsionOrder for a divisor spec ([T] Ch 6 Sec 3). The order op modulo the smaller good prime p is searched (orderModPSpec); modulo q the order must then be n0 p^a q^b with n0 the prime-to-pq part of op, so the least a, b with p^a q^b n0 c = 0 are found by repeated multiplication (O(log) class operations, no second search). Mismatches are NonElementary certificates.";
torsionOrderSpec[ctx_Association, spec_Association] := Module[
  {gps, p, q, op, oq = None, n0p, n0q, fr, red, Fq, Jn, cq, weil, A, Bq, cprime},
  If[ctx["genus"] === 0, tragerVerbose[1, "torsion", "genus 0: every degree-0 divisor is principal, N = 1"]; Return[1]];
  (* over Q(parameters): the order at a good specialisation (E4.4d) *)
  If[tragerParams =!= {}, Return[paramTorsionOrderSpec[ctx, spec], Module]];
  gps = goodPrimes[ctx, 2];
  {p, q} = #["p"] & /@ gps;
  tragerVerbose[1, "torsion by reduction ([T] Ch 6 Sec 2-3)", "genus" -> ctx["genus"], "good primes p, q" -> {p, q}];
  (* the order at p is searched by baby-step giant-step, about Sqrt[order]
     class operations -- for a divisor of infinite order Sqrt[#J] ~
     p^(genus/2): at genus 13 and p = 5 some 35000, minutes.  The search runs
     as before up to the bound budget^2 (radicalOrderCap); past it a decline
     that TragerIntegrate answers by the general engine on the curve
     (generalTorsionFallback), whose class numbers come from the L-polynomial
     and whose primes include GF(p^f) and the curve's own infinity.  An order
     found below the cap takes exactly the former route *)
  op = If[!TrueQ[tragerOption["GeneralTorsionFallback"]],
    orderModPSpec[ctx, spec, gps[[1]]],
    (* first a search up to the budget (orders of torsion divisors are small:
       found here exactly as before); past it, the general engine when the
       full search would cost more than the budget (about p^(genus/2) steps
       for a divisor of infinite order), the full search otherwise *)
    Module[{r0 = catchTrager[Block[{radicalOrderCap = tragerOption["RadicalTorsionBudget"]},
        orderModPSpec[ctx, spec, gps[[1]]]]]},
      Which[
        !tragerFailQ[r0], r0,
        MatchQ[r0, tragerFail["Decline", _, a_Association /; TrueQ[Lookup[a, "generalFallback", False]]]] &&
          N[Sqrt[p]^ctx["genus"]] > tragerOption["RadicalTorsionBudget"], Throw[r0, "TragerFail"],
        MatchQ[r0, tragerFail["Decline", _, a_Association /; TrueQ[Lookup[a, "generalFallback", False]]]],
          orderModPSpec[ctx, spec, gps[[1]]],
        True, Throw[r0, "TragerFail"]]]];
  n0p = op/(pPart[op, p] pPart[op, q]);
  {fr, red} = modPFrame[ctx, gps[[2]]];
  Fq = fieldGF[q];
  cq = specFrameClass[Fq, fr, spec, red];
  weil = weilBound[q, ctx["genus"]];
  A = Floor[Log[p, weil]]; Bq = Floor[Log[q, weil]];
  cprime = If[n0p === 1, cq, jacMultiple[Fq, fr["B"], cq, n0p]];
  (* c' has order p^a' q^b' (if it is torsion of the predicted shape), and    *)
  (* p^a q^b c' = 0 iff a >= a' and b >= b'.  So a' is the least a with        *)
  (* p^a (q^Bq c') = 0 and then b' the least b with q^b (p^a' c') = 0: A + 2 Bq *)
  (* multiplications instead of the (A + 1)(Bq + 1) of a joint search.         *)
  Module[{yq = cprime, xa, a = 0, b = 0, ok = True},
    Do[yq = jacMultiple[Fq, fr["B"], yq, q], {Bq}];
    xa = yq;
    While[!jacZeroQ[xa] && a < A, a++; xa = jacMultiple[Fq, fr["B"], xa, p]];
    If[!jacZeroQ[xa], ok = False];
    If[ok,
      xa = cprime;
      Do[xa = jacMultiple[Fq, fr["B"], xa, p], {a}];
      While[!jacZeroQ[xa] && b < Bq, b++; xa = jacMultiple[Fq, fr["B"], xa, q]];
      If[jacZeroQ[xa], oq = n0p p^a q^b]]];
  If[oq === None, throwNonElementary["residue divisor of infinite order: its orders modulo " <>
      ToString[p] <> " and " <> ToString[q] <> " disagree", <|"OrderModP" -> op, "Primes" -> {p, q}|>]];
  (* the prime-to-pq part modulo q must be all of n0p, not a proper divisor *)
  Do[
    If[jacZeroQ[jacMultiple[Fq, fr["B"], cq, oq/r]],
      throwNonElementary["residue divisor of infinite order: its orders modulo " <>
        ToString[p] <> " and " <> ToString[q] <> " disagree", <|"OrderModP" -> op, "Primes" -> {p, q}|>]],
    {r, If[n0p === 1, {}, First /@ FactorInteger[n0p]]}];
  n0q = oq/(pPart[oq, p] pPart[oq, q]);
  If[n0p =!= n0q, throwInternal["TorsionPrimeToPQMismatch"]];
  tragerVerbose[1, "torsion order (two-prime certificate)", "order mod p" -> {p, op}, "order mod q" -> {q, oq},
    "prime-to-pq part" -> n0p, "N" -> n0p pPart[oq, p] pPart[op, q]];
  n0p pPart[oq, p] pPart[op, q]];

torsionScreen::usage = "torsionScreen[ctx, spec, Nn] is False when Nn delta (delta the divisor spec) is shown NOT principal by reduction: Nn times its class is nonzero over GF(r) at one of tragerOption[\"TorsionScreenPrimes\"] good primes r beyond the two that determined Nn. Reduction at a good prime is a homomorphism of divisor class groups, so Nn delta principal forces Nn delta-bar principal; a False is therefore a proof, and with Nn the only possible order (torsionOrderSpec) a proof that delta has infinite order. True means no prime refuted it (the characteristic-0 test still decides). Genus 0 is always True. torsionScreen[ctx, spec, Infinity] is False: Infinity is the order Trager`TorsionOrder answers for a divisor proven of infinite order, no multiple of which is principal.";
torsionScreen[_Association, _Association, Infinity] := False;
torsionScreen[ctx_Association, spec_Association, Nn_Integer] := Module[
  {found, want, fr, red, Fr, Jn, c},
  If[ctx["genus"] === 0, Return[True]];
  If[tragerParams =!= {}, Return[paramTorsionScreen[ctx, spec, Nn], Module]];
  want = 2 + tragerOption["TorsionScreenPrimes"];
  (* the good primes in order, as goodPrimes picks them (the first two fixed Nn) *)
  found = goodPrimes[ctx, want];
  Catch[
    Do[
      {fr, red} = modPFrame[ctx, g];
      Fr = fieldGF[g["p"]];
      c = specFrameClass[Fr, fr, spec, red];
      If[!jacZeroQ[If[Nn === 1, c, jacMultiple[Fr, fr["B"], c, Nn]]],
        tragerVerbose[1, "torsionScreen", "N delta is not principal modulo " <> ToString[g["p"]] <> " (N = " <> ToString[Nn] <> ")"];
        Throw[False, "torsionScreen"]],
      {g, Drop[found, Min[2, Length[found]]]}];
    True, "torsionScreen"]];

(* -------------------------------------------------------------------------- *)
(* Phase 4.4 step 3: torsion over C = Q(parameters) by specialising them       *)
(* (docs/notes/bronstein_extensions.tex, E4.4d).                               *)
(*                                                                            *)
(* A good specialisation a -> a0 in Q^r keeps the curve (degree, squarefree   *)
(* profile, genus), the branch-free denominator (degree, squarefree, coprime  *)
(* to G, Res(Bp, Ep) != 0), the residue field (mu(a0, t) irreducible of the   *)
(* same degree: a single primitive element, so this is the compositum         *)
(* condition), the residues (distinct, nonzero; the residue polynomial stays  *)
(* squarefree with no zero root) and the degree of every residue place.  The  *)
(* specialisation of the smooth model is then injective on torsion (Lemma     *)
(* E4.4), so                                                                  *)
(*   - delta_0 of infinite order  =>  delta of infinite order (a certificate  *)
(*     over C: torsionOrderSpec's own NonElementary at a0 is kept);           *)
(*   - delta of order N           =>  delta_0 of order exactly N,             *)
(* and N0 = ord delta_0 is the only possible order.  Principality of N0 delta *)
(* is decided over C by the caller (generatorTerms: principalGenerator over   *)
(* fieldFn), which is Theorem E4.4(2).  The screen is sound the same way: N   *)
(* delta principal over C forces N delta_0 principal, so a refutation at a0   *)
(* (at a good prime of the specialised curve) is a proof.                     *)
(* -------------------------------------------------------------------------- *)

tragerOption["SpecializationTries"] = 40;
tragerOption["SpecializationRounds"] = 8;
tragerOption["SpecializationHeight"] = 11;

paramSpecializationPoint::usage = "paramSpecializationPoint[vars, try] is the deterministic try-th candidate specialisation of the parameters vars: rules v -> rational. Candidates of round r = Quotient[try - 1, tragerOption[\"SpecializationTries\"]] have numerators below tragerOption[\"SpecializationHeight\"] 2^r and denominators up to 7 2^r, so the search never cycles through a finite set (as brSpecializationPoint).";
paramSpecializationPoint[vars_List, try_Integer] := Module[{r = Quotient[try - 1, tragerOption["SpecializationTries"]], h, d},
  h = tragerOption["SpecializationHeight"] 2^r; d = 7 2^r;
  MapIndexed[
    #1 -> (Mod[7919 First[#2]^2 + 104729 try + 31 First[#2] try^2, h] + 2)/
          (Mod[13 try + 5 First[#2], d] + 1) &, vars]];

paramSpecializeValue::usage = "paramSpecializeValue[e, sigma] is e (an expression, or a list of them) with the parameter rules sigma applied and put over a common denominator, or $Failed when a denominator vanishes.";
paramSpecializeValue[e_List, sigma_List] := With[{v = paramSpecializeValue[#, sigma] & /@ e},
  If[MemberQ[v, $Failed], $Failed, v]];
paramSpecializeValue[e_, sigma_List] := Module[{t = Together[e], d},
  d = Together[Denominator[t] /. sigma];
  If[d === 0, $Failed, Together[(Numerator[t] /. sigma)/d]]];

paramSquarefreeProfile::usage = "paramSquarefreeProfile[p, x] is the sorted list {{deg_x, multiplicity}, ...} of the squarefree decomposition of p in x: for each multiplicity the total degree of the factors of p that occur to it. Only the decomposition is compared, not a factorisation: tragerSquareFreeList may return irreducible factors over Q(params) (two quadratics) where it returns their product at a specialisation (one quartic), and the specialisation is good for the curve exactly when every multiplicity keeps its degree.";
paramSquarefreeProfile[p_, x_Symbol] := Module[{fl = Select[tragerSquareFreeList[Expand[p]], !FreeQ[#[[1]], x] &]},
  If[TrueQ[tragerOption["SpecializationProfile"]],
    Sort[{Total[Exponent[#, x] & /@ #[[All, 1]]], #[[1, 2]]} & /@ GatherBy[fl, Last]],
    (* the former profile: the list of factors as returned, which compared a
       factorisation over Q(params) with a squarefree part at a0 *)
    Sort[{Exponent[#[[1]], x], #[[2]]} & /@ fl]]];
tragerOption["SpecializationProfile"] = True;

paramPlaceDegree::usage = "paramPlaceDegree[F, Bp, N, G, Ep, a, m, x] is the degree over F of the divisor of the residue places with residue a: deg gcd(Bp, N^m G - a^m Ep^m).";
paramPlaceDegree[F_Association, Bp_, N_, G_, Ep_, a_, m_Integer, x_Symbol] :=
  kDeg[F, kGCD[F, Bp, kc[F, N^m G - a^m Ep^m], x], x];

paramSpecializedField::usage = "paramSpecializedField[F, sigma] is the residue field F (fieldFn over the parameters, with or without an extension) at the specialisation sigma: fieldQ[] without an extension, fieldNF[t, mu(a0), None] with one; $Failed when mu(a0) loses its degree, a denominator vanishes or mu(a0) is reducible over Q.";
paramSpecializedField[F_Association, sigma_List] := Module[{t, mu, mus, fl},
  If[!fieldExtQ[F], Return[fieldQ[]]];
  t = F["t"]; mu = F["mu"];
  mus = paramSpecializeValue[mu, sigma];
  If[mus === $Failed, Return[$Failed]];
  mus = Expand[mus];
  If[Exponent[mus, t] =!= Exponent[mu, t] || !FreeQ[Denominator[Together[mus]], t], Return[$Failed]];
  fl = Select[FactorList[mus], !FreeQ[#[[1]], t] &];
  If[Length[fl] =!= 1 || fl[[1, 2]] =!= 1, Return[$Failed]];
  fieldNF[t, mus, None]];

paramGoodWhy::usage = "paramGoodWhy is the reason the last point given to paramGoodSpecialization was not good, for Trager`$ParamPointLog.";
paramGoodWhy = None;
pgsFail::usage = "pgsFail[why] records why in paramGoodWhy and is $Failed (paramGoodSpecialization's value at a point that is not good).";
pgsFail[why_String] := (paramGoodWhy = why; $Failed);

paramGoodSpecialization::usage = "paramGoodSpecialization[ctx, spec, sigma] is {ctx0, spec0}, the component context ctx and divisor spec at the specialisation sigma of the parameters, when sigma is good for them (see the section header), else $Failed. The specialised context is over Q or a number field and has the same genus.";
paramGoodSpecialization[ctx_Association, spec_Association, sigma_List] := Module[
  {B = ctx["B"], x, m, G, F = ctx["F"], Fs, Gs, Ns, Es, Eps, Bps, res, ress, sres, sref, Rs, red, ctx0, spec0, al, rc0},
  x = B["x"]; m = B["m"]; G = B["G"];
  If[KeyExistsQ[ctx, "goodQ"], Return[pgsFail["the caller's own conditions are not specialisable"]]];          (* a caller's own conditions: not specialisable *)
  Fs = paramSpecializedField[F, sigma];
  If[Fs === $Failed, Return[pgsFail["the residue field changes"]]];
  {Gs, Ns, Es, Eps, Bps} = paramSpecializeValue[#, sigma] & /@ {G, ctx["N"], ctx["E"], ctx["Ep"], ctx["Bp"]};
  If[MemberQ[{Gs, Ns, Es, Eps, Bps}, $Failed], Return[pgsFail["a value has a pole at the point"]]];
  {Gs, Bps} = Expand /@ {Gs, Bps};
  (* the curve: degree, squarefree profile, genus *)
  If[Exponent[Gs, x] =!= Exponent[G, x] || paramSquarefreeProfile[Gs, x] =!= paramSquarefreeProfile[G, x], Return[pgsFail["the curve changes degree or squarefree profile"]]];
  If[curveGenus[m, Gs, x] =!= ctx["genus"], Return[pgsFail["the genus changes"]]];
  (* the branch-free denominator and E *)
  If[Exponent[Bps, x] =!= Exponent[ctx["Bp"], x] || Exponent[Numerator[Together[Es]], x] =!= Exponent[Numerator[Together[ctx["E"]]], x], Return[pgsFail["the branch-free denominator or E changes degree"]]];
  If[Exponent[Bps, x] > 0 && (Exponent[PolynomialGCD[Bps, D[Bps, x]], x] > 0 ||
       Exponent[PolynomialGCD[Bps, Gs], x] > 0 || Resultant[Bps, Numerator[Together[Eps]], x] === 0), Return[pgsFail["the branch-free denominator is not squarefree or meets the curve's branch points"]]];
  (* the residues: specialised in F0, distinct and nonzero *)
  red[a_] := Module[{v = paramSpecializeValue[a, sigma]}, If[v === $Failed, $Failed, kc[Fs, v]]];
  res = ctx["residues"];
  ress = red /@ res;
  If[MemberQ[ress, $Failed] || MemberQ[ress, 0] || !DuplicateFreeQ[ress], Return[pgsFail["two residues meet, or one vanishes or has a pole"]]];
  sres = red /@ spec["res"];
  If[MemberQ[sres, $Failed] || MemberQ[sres, 0] || !DuplicateFreeQ[sres], Return[pgsFail["two residues of the divisor meet, or one vanishes or has a pole"]]];
  (* the residue polynomial (all residues of the component, every factor) *)
  If[KeyExistsQ[ctx, "R"] && ctx["R"] =!= 1,
    Rs = paramSpecializeValue[ctx["R"], sigma];
    If[Rs === $Failed, Return[pgsFail["the residue polynomial has a pole at the point"]]];
    Rs = Expand[Numerator[Together[Rs]]];
    If[Exponent[Rs, ctx["Z"]] =!= Exponent[Numerator[Together[ctx["R"]]], ctx["Z"]] ||
       Discriminant[Rs, ctx["Z"]] === 0 || (Rs /. ctx["Z"] -> 0) === 0, Return[pgsFail["the residue polynomial changes degree, is not squarefree or has a zero root"]]]];
  (* every residue place keeps its degree *)
  Do[
    If[paramPlaceDegree[F, ctx["Bp"], ctx["N"], G, ctx["Ep"], spec["res"][[i]], m, x] =!=
       paramPlaceDegree[Fs, Bps, Ns, Gs, Eps, sres[[i]], m, x], Return[pgsFail["a residue place changes degree"], Module]],
    {i, Length[sres]}];
  (* the frame root and the ordinary reference points stay what they are *)
  al = Lookup[ctx, "alpha", None];
  If[al =!= None,
    al = paramSpecializeValue[al, sigma];
    If[al === $Failed || GCD[rootMultiplicity[fieldQ[], Gs, al, x], m] =!= 1, Return[pgsFail["the frame root changes"]]]];
  rc0 = Lookup[ctx, "refc", None];
  If[rc0 =!= None,
    rc0 = paramSpecializeValue[rc0, sigma];
    If[rc0 === $Failed || Together[Gs /. x -> rc0] === 0 || Together[Es /. x -> rc0] === 0 ||
       Together[Bps /. x -> rc0] === 0, Return[pgsFail["the reference point changes"]]]];
  sref = spec["ref"];
  If[MatchQ[sref, {"R0", _, _}],
    With[{c0 = paramSpecializeValue[sref[[2]], sigma]},
      If[c0 === $Failed || Together[Gs /. x -> c0] === 0 || Together[Es /. x -> c0] === 0 ||
         Together[Bps /. x -> c0] === 0, Return[pgsFail["the reference point changes"], Module]];   (* a bare Return leaves only the With *)
      sref = {"R0", c0, sref[[3]]}]];
  If[KeyExistsQ[spec, "facs"] || KeyExistsQ[ctx, "facs"], Return[pgsFail["factor divisors are not specialised"]]];
  If[MatchQ[sref, {"Pt", __}], Return[pgsFail["a reference place is not specialised"]]];   (* factor divisors: not used with parameters *)
  ctx0 = Join[ctx, <|"B" -> curveBasis[m, Gs, x], "F" -> Fs, "residues" -> ress,
    "N" -> Ns, "E" -> Es, "Ep" -> Eps, "Bp" -> Bps|>];
  If[KeyExistsQ[ctx, "R"] && ctx["R"] =!= 1, ctx0["R"] = Rs];
  If[KeyExistsQ[ctx, "alpha"], ctx0["alpha"] = al];
  If[KeyExistsQ[ctx, "refc"], ctx0["refc"] = rc0];
  spec0 = Join[spec, <|"res" -> sres, "ref" -> sref|>];
  {ctx0, spec0}];

paramSpecialization::usage = "paramSpecialization[ctx, spec] is {ctx0, spec0} at the first good specialisation (paramGoodSpecialization) of the parameters among the deterministic candidates of growing height (paramSpecializationPoint). Every goodness condition fails only on a thin set (Hilbert irreducibility for mu and the place degrees, a proper hypersurface for the rest), so the search succeeds; exhausting it is an Internal error, never a certificate.";
paramSpecialization[ctx_Association, spec_Association] := Module[{s, r},
  Do[
    s = paramSpecializationPoint[tragerParams, try];
    r = paramGoodSpecialization[ctx, spec, s];
    paramPointNote["torsion order (paramSpecialization)", s, If[r === $Failed, paramGoodWhy, "good"]];
    tragerVerbose[If[r === $Failed, 2, 1], "parameter specialisation (paramSpecialization)", "point" -> s,
      If[r === $Failed, "not good (the curve, residues or places change)", "good: the torsion is computed there"]];
    If[r =!= $Failed, Return[r, Module]],
    {try, 1, tragerOption["SpecializationTries"] tragerOption["SpecializationRounds"]}];
  throwInternal["NoGoodParameterSpecialization", <|"params" -> tragerParams|>]];

paramTorsionOrderSpec::usage = "paramTorsionOrderSpec[ctx, spec] is torsionOrderSpec over Q(parameters): the order N0 of the divisor at a good specialisation (paramSpecialization), computed over Q or a number field. It is the only possible order of the divisor over C (Lemma E4.4); a NonElementary thrown at the specialisation (orders modulo two primes disagree) is a certificate over C.";
paramTorsionOrderSpec[ctx_Association, spec_Association] := Module[{cs = paramSpecialization[ctx, spec]},
  Block[{tragerParams = {}}, torsionOrderSpec[cs[[1]], cs[[2]]]]];

paramTorsionScreen::usage = "paramTorsionScreen[ctx, spec, Nn] is torsionScreen over Q(parameters), on a good specialisation: Nn delta principal over C forces Nn delta_0 principal, so False is a proof.";
paramTorsionScreen[ctx_Association, spec_Association, Nn_Integer] := Module[{cs = paramSpecialization[ctx, spec]},
  Block[{tragerParams = {}}, torsionScreen[cs[[1]], cs[[2]], Nn]]];
