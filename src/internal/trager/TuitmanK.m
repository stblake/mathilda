(* ::Package:: *)

(* ========================================================================== *)
(* TuitmanK.m -- the L-polynomial of a curve over a number field K at a       *)
(*               degree-1 prime, by Tuitman's algorithm on the record over K   *)
(*               (TRAGER_PLAN.md, the good-prime bound, Theorem T').           *)
(*                                                                            *)
(* WHY.  The general torsion needs the class number h = L(1) at a first good  *)
(* prime.  Above the place-count range it comes from p-adic cohomology:       *)
(* Kedlaya's algorithm for degree 2 in y and binomials, Tuitman's for every    *)
(* other plane curve (src/alg_curves/ac_tuitman.c).  Tuitman's kernel builds   *)
(* its exact data over Q; a curve whose equation carries algebraic constants   *)
(* is handed an integer lift of its reduction mod P instead, and when theta is *)
(* a special member of its family (y^3 + y^2 + (x^2 - 2)(x - Sqrt[2])(x^12 +   *)
(* 1): a node at x = Sqrt[2]) every lift has a larger genus, fails the        *)
(* kernel's hypotheses at every prime, and the integral was reported           *)
(* "implementation incomplete" (864 s).                                       *)
(*                                                                            *)
(* HOW.  The kernel's p-adic half reads its record only through maps to       *)
(* Z/p^W and mod p.  So the record is built here over K exactly -- the same   *)
(* model as the kernel's (the general record: x = a + 1/z, Yv monic, a basis  *)
(* normal at infinity; Tuitman's x is z, his X = a + 1/x the record's shift)  *)
(* -- every element of K, a polynomial in the generator t of constNF[], is    *)
(* mapped to Z/p^N by t -> t_N, the Hensel lift of rho = gfConstRoot[p] (the  *)
(* degree-1 prime P every reduction at p uses), and the images go to          *)
(* c["TuitmanLPolynomialData", data, p, N], c an integer lift of the curve    *)
(* mod P (the kernel reads only its reduction).  The exact quantities the     *)
(* kernel cannot form on images (the exponents k and quotients r^k / den)     *)
(* come with the data.                                                        *)
(*                                                                            *)
(* SOUNDNESS.  The kernel's own checks (Newton's residual, the divisions, the *)
(* residues, p-integrality, the functional equation, the Weil bounds, N_1     *)
(* against a count of places of the reduction) gate its answer, and the       *)
(* caller asserts Lagrange (h cl = 0) before reading an order off h: an order *)
(* read off any multiple of it is exact.                                      *)
(* ========================================================================== *)

tragerOption["TuitmanOverK"] = True;

tuitmanKInfinityExponent::usage = "tuitmanKInfinityExponent[g, y, z] is the least k >= 0 with deg_z c_j <= k (n - j) for every coefficient c_j of y^j in the monic curve g(z, y): y z^(-k) is then regular over z = infinity.";
tuitmanKInfinityExponent[g_, y_Symbol, z_Symbol] := With[{n = Exponent[g, y]},
  Max[0, Max[Table[With[{c = Coefficient[g, y, j]}, If[c === 0, 0, Ceiling[Exponent[c, z]/(n - j)]]], {j, 0, n - 1}]]]];

tuitmanKNumDen::usage = "tuitmanKNumDen[K, e, z] is {num, den} with e = num/den over K, den monic in z, gcd_K(num, den) = 1: rc rationalises a denominator by its norm (z - Sqrt[2] becomes z^2 - 2), whose conjugate factors are no poles of e and need not divide a power of r; they are cancelled here over K.";
tuitmanKNumDen[K_Association, e_, z_Symbol] := Module[{nd = rcNumDen[K, e], num, den, gc},
  num = kc[K, nd[[1]]]; den = kc[K, nd[[2]]];
  If[num === 0, Return[{0, 1}, Module]];
  gc = kGCD[K, num, den, z];
  If[kDeg[K, gc, z] > 0, num = kExactQuo[K, num, gc, z]; den = kExactQuo[K, den, gc, z]];
  With[{lc = kLC[K, den, z]}, {kc[K, num kInv[K, lc]], kMonic[K, den, z]}]];

tuitmanKRecord::usage = "tuitmanKRecord[g, y, z] is the exact data of Tuitman's algorithm for the monic curve g(z, y) = 0 over the number field K = constNF[] (the record's model: Tuitman's x is z, the points over z = infinity unramified), as an Association: \"K\", \"kinf\", \"n\", \"genus\", \"sumdeg\" (the index degree of the model), \"Q\" (the coefficients of y^0..y^n over K[z]), \"A\", \"del\", \"Winv\", \"rho\", \"r\", \"cst\", \"M\", \"gnum\", \"gden\", \"lam\" ({i, e} pairs), \"rfac\", \"lmask\", \"kd\", \"kg\", \"rkd\", \"rkg\" (every polynomial over K in z, written in K's generator), or None when z = infinity is not ordinary for any y z^(-k) or a construction step does not apply. Memoised per curve.";
(* memoised per curve AND constant field: the record embeds K = constNF[],
   and a record of one field read under another gave images of a stale mu
   (R5-C01: a decline at good primes, a latent false generalFirstPrimeKernelK) *)
tuitmanKRecord[g0_, y_Symbol, z_Symbol] := tuitmanKRecordMemo[g0, y, z, tragerExtension[]];
tuitmanKRecordMemo::usage = "tuitmanKRecordMemo[g, y, z, ext] is tuitmanKRecord for the constant field of the generators ext (tragerExtension[]), memoised per curve and field.";
tuitmanKRecordMemo[g0_, y_Symbol, z_Symbol, ext_List] := tuitmanKRecordMemo[g0, y, z, ext] = Module[
  {K = constNF[], g, n, kinf, B, W, rows, del, A, Winv, cst, disc, r, E, q, M, gy, inv, gnum, gden, rd,
   facs, lam, lmask, kd, kg, rkd, rkg, kexp, sumdeg, genus},
  g = kc[K, Expand[g0]];
  n = Exponent[g, y];
  If[n < 2, Return[None, Module]];
  kinf = tuitmanKInfinityExponent[g, y, z];
  (* the model of the general record: a curve handed over by the torsion
     (its record curve) is monic and ordinary over z = infinity already; any
     other curve f(z, y) is moved there first, z -> a + 1/z at an ordinary
     point a, y -> y / (lc z^k) monic (generalBaseStage), the same function
     field and so the same L-polynomial *)
  If[Coefficient[g, y, n] =!= 1 || !ordinaryAtInfinityQ[K, Together[g /. y -> y z^kinf], y, z],
    g = Module[{lc = Coefficient[g, y, n], yh = Unique["Trager`Private`tkh"], Fm, k, a},
      Fm = kc[K, Together[lc^(n - 1) (g /. y -> yh/lc)]];
      k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, yh, j], z]/(n - j)], {j, 0, n - 1}]]];
      a = generalShiftPoint[g, y, z, 1];
      kc[K, Together[z^(n k) (Fm /. {z -> a + 1/z, yh -> y/z^k})]]];
    kinf = tuitmanKInfinityExponent[g, y, z]];
  If[Coefficient[g, y, n] =!= 1 || !ordinaryAtInfinityQ[K, Together[g /. y -> y z^kinf], y, z], Return[None, Module]];
  B = Quiet[catchTrager[Block[{tragerBaseOverride = K}, generalCurve[g, y, z, kinf, K]]]];
  If[!AssociationQ[B] || B["dimL1"] =!= 1, Return[None, Module]];
  genus = B["genus"];
  If[genus < 1, Return[None, Module]];
  W = B["W"];
  (* each row: its own monic denominator over K and polynomial numerators *)
  del = Table[kMonic[K, kLCM[K, tuitmanKNumDen[K, #, z][[2]] & /@ W[[d]], z], z], {d, n}];
  A = Table[With[{nd = tuitmanKNumDen[K, W[[d, k]], z]}, kc[K, nd[[1]] kExactQuo[K, del[[d]], nd[[2]], z]]], {d, n}, {k, n}];
  If[!AllTrue[Flatten[A], PolynomialQ[#, z] &], Return[None, Module]];
  Winv = Map[kc[K, rc[K, #]] &, B["Winv"], {2}];
  If[!AllTrue[Flatten[Winv], PolynomialQ[#, z] &], Return[None, Module]];
  cst = Table[With[{tl = B["tensor"][[i, j]]},
      Table[kc[K, rc[K, Lookup[Association[Rule @@@ tl], k - 1, 0]]], {k, n}]], {i, n}, {j, n}];
  If[!AllTrue[Flatten[cst], PolynomialQ[#, z] &], Return[None, Module]];
  (* r: the squarefree part over K of disc_y(g), monic *)
  disc = kc[K, Discriminant[g, y]];
  r = kMonic[K, kExactQuo[K, disc, kGCD[K, disc, D[disc, z], z], z], z];
  sumdeg = (Exponent[disc, z] - (2 genus - 2 + 2 n))/2;
  If[!IntegerQ[sumdeg] || sumdeg < 0, Return[None, Module]];
  (* the connection: E w' = Md w, r w' = (r/E) Md w *)
  E = kMonic[K, B["E"], z];
  If[kRem[K, r, E, z] =!= 0, throwInternal["tuitmanKConnectionDenominator", <|"r" -> r, "E" -> E|>]];
  q = kExactQuo[K, r, E, z];
  M = Map[kc[K, q #] &, B["Md"], {2}];
  (* 1/g_y on the basis, numerator and monic denominator per coordinate *)
  gy = afFromPowerList[K, B, polyReduceY[K, CoefficientList[D[g, y], y], B["h"]]];
  inv = afDivide[K, B, afOne[B], gy];
  {gnum, gden} = Transpose[tuitmanKNumDen[K, #, z] & /@ inv];
  If[!AllTrue[gnum, PolynomialQ[#, z] &], Return[None, Module]];
  (* the eigenvalues i/e of the residue matrices over each factor of r *)
  facs = factorOverField[K, r, z];
  rd = kc[K, D[r, z]];
  lam = Flatten[Table[If[GCD[i, e] === 1, {{i, e}}, {}], {e, 1, n}, {i, 0, e - 1}], 2];
  lmask = Table[
      With[{det = kc[K, Det[Table[kc[K, lm[[2]] M[[j, k]] - If[j === k, lm[[1]] rd, 0]], {j, n}, {k, n}]]]},
        Table[If[det === 0 || kRem[K, det, ft, z] === 0, 1, 0], {ft, facs}]],
      {lm, lam}];
  (* keep the eigenvalues that occur somewhere; the value part 0 over every factor *)
  With[{keep = Select[Range[Length[lam]], Total[lmask[[#]]] > 0 &]},
    lam = lam[[keep]]; lmask = lmask[[keep]]];
  If[lam === {} || lam[[1]] =!= {0, 1} || !AllTrue[lmask[[1]], # === 1 &], Return[None, Module]];
  (* the exponents and the quotients r^k / den, exact over K *)
  kexp[den_] := Module[{pw = 1, k = 0},
    While[k <= 64 && kRem[K, pw, den, z] =!= 0, pw = kc[K, pw r]; k++];
    If[k > 64, None, {k, kExactQuo[K, pw, den, z]}]];
  kd = kexp /@ del; kg = kexp /@ gden;
  If[MemberQ[kd, None] || MemberQ[kg, None], Return[None, Module]];
  <|"K" -> K, "g" -> g, "kinf" -> kinf, "n" -> n, "genus" -> genus, "sumdeg" -> sumdeg,
    "Q" -> Table[Coefficient[g, y, i], {i, 0, n}], "A" -> A, "del" -> del, "Winv" -> Winv,
    "rho" -> B["delta"], "r" -> r, "cst" -> cst, "M" -> M, "gnum" -> gnum, "gden" -> gden,
    "lam" -> lam, "rfac" -> facs, "lmask" -> Transpose[lmask],
    "kd" -> kd[[All, 1]], "kg" -> kg[[All, 1]], "rkd" -> kd[[All, 2]], "rkg" -> kg[[All, 2]]|>];

tuitmanKHenselRoot::usage = "tuitmanKHenselRoot[mu, t, rho, p, N] is the root of mu congruent to rho mod p in Z/p^N (Newton's iteration; rho a simple root of mu mod p), or None when mu' (rho) is 0 mod p or a denominator of mu is not a p-unit.";
tuitmanKHenselRoot[mu_, t_Symbol, rho_Integer, p_Integer, N_Integer] := Module[{m = 1, x = Mod[rho, p], pm, f, fp, num},
  If[!AllTrue[Cases[{mu}, q_Rational :> Denominator[q], {0, Infinity}], Mod[#, p] =!= 0 &], Return[None, Module]];
  (* rho must be a simple root of mu mod p (a stale mu or a wrong prime is caught here) *)
  If[Mod[Numerator[Together[mu /. t -> rho]] PowerMod[Denominator[Together[mu /. t -> rho]], -1, p], p] =!= 0,
    Return[None, Module]];
  If[Mod[Numerator[Together[D[mu, t] /. t -> rho]] PowerMod[Denominator[Together[D[mu, t] /. t -> rho]], -1, p], p] === 0,
    Return[None, Module]];
  While[m < N,
    m = Min[2 m, N]; pm = p^m;
    f = Together[mu /. t -> x]; fp = Together[D[mu, t] /. t -> x];
    num = Mod[Numerator[f] PowerMod[Denominator[f], -1, pm], pm];
    x = Mod[x - num PowerMod[Mod[Numerator[fp] PowerMod[Denominator[fp], -1, pm], pm], -1, pm], pm]];
  x];

tuitmanKImage::usage = "tuitmanKImage[e, t, tN, pN, z] is the list of coefficients (low degree first) of the polynomial e over K (in its generator t) in z, each mapped to Z/pN by t -> tN; Throws \"tuitmanKImage\" when a denominator is not a unit.";
tuitmanKImage[e_, t_Symbol, tN_Integer, pN_Integer, z_Symbol] := Map[
  Function[c, With[{v = Together[c /. t -> tN]},
    If[GCD[Denominator[v], pN] =!= 1, Throw[None, "tuitmanKImage"]];
    Mod[Numerator[v] PowerMod[Denominator[v], -1, pN], pN]]],
  If[e === 0, {0}, CoefficientList[Expand[e], z]]];

tuitmanKLPolynomial::usage = "tuitmanKLPolynomial[g, y, z, p, genus] is the L-polynomial {a_0 = 1, ..., a_(2 genus)} of the curve g(z, y) = 0 over K = constNF[] (g monic in y, with algebraic constants) reduced at the degree-1 prime above p that gfMod uses, by Tuitman's algorithm on the record over K (tuitmanKRecord, c[\"TuitmanLPolynomialData\"]), or None when the record does not apply, the prime is not usable, or the kernel declines or fails its checks there.";
tuitmanKLPolynomial[g0_, y_Symbol, z_Symbol, p_Integer, genus_Integer] := Module[
  {R = tuitmanKRecord[g0, y, z], K, t, rho, N, tN, pN, img, data, lift, X = Unique["Trager`Private`tkX"],
   Yp = Unique["Trager`Private`tkY"], out = None, res, n},
  If[R === None || R["genus"] =!= genus || p <= R["n"], Return[None, Module]];
  K = R["K"]; t = K["t"]; n = R["n"];
  rho = gfConstRoot[p];
  If[!IntegerQ[rho], Return[None, Module]];
  (* an integer lift of the curve mod P, in coordinates where the kernel's
     shift is a = 0: X = 1/z, Y' = y z^(-kinf); its fibre over X = 0 is the
     record's ordinary fibre at infinity *)
  (* the model curve R["g"] is written in K's generator: back to explicit
     constants for gfMod's reduction at P *)
  lift = Quiet[Check[gfMod[Expand[constFieldReadback[K, Expand[Together[X^(n R["kinf"]) (R["g"] /. {z -> 1/X, y -> Yp X^(-R["kinf"])})]]]], p], None]];
  If[lift === None || !PolynomialQ[lift, {X, Yp}] || Exponent[lift, Yp] =!= n, Return[None, Module]];
  N = 40;
  Do[
    tN = tuitmanKHenselRoot[K["mu"], t, rho, p, N];
    If[tN === None, Return[None, Module]];
    pN = p^N;
    img[e_] := tuitmanKImage[kc[K, e], t, tN, pN, z];
    data = Catch[{0, n, R["genus"], R["sumdeg"],
        img /@ R["Q"], img /@ Flatten[R["A"]], img /@ R["del"], img /@ Flatten[R["Winv"]],
        R["rho"], img[R["r"]], img /@ Flatten[R["cst"]], img /@ Flatten[R["M"]],
        img /@ R["gnum"], img /@ R["gden"],
        R["lam"][[All, 1]], R["lam"][[All, 2]],
        img /@ R["rfac"], Flatten[R["lmask"]],
        R["kd"], R["kg"], img /@ R["rkd"], img /@ R["rkg"], R["kinf"]}, "tuitmanKImage"];
    If[data === None, Return[None, Module]];
    res = Quiet[AlgebraicCurve[lift, {X, Yp}]["TuitmanLPolynomialData", data, p, N]];
    Which[
      VectorQ[res, IntegerQ] && Length[res] === 2 genus + 1, out = res; Break[],
      MatchQ[res, {"Precision", _Integer}], N = res[[2]] + 4,
      True, Break[]],
    {2}];
  out];

tuitmanKBadNorms::usage = "tuitmanKBadNorms[g, y, z] is the bad set of Theorem T' (TRAGER_PLAN.md) for the record tuitmanKRecord[g, y, z] over K: a list of nonzero integers such that at every prime p > n dividing none of them, with a degree-1 prime P above p (gfConstRoot), the images of the record meet every hypothesis of Tuitman's kernel -- the norms to Q of lc_z disc_y g and disc_z r, of the determinant of the leading matrix at infinity and of the discriminant of the fibre at infinity, the rational denominators of every K-coefficient of the data, disc(mu), and the eigenvalue differences i_l e_j - i_j e_l. None when the record does not apply.";
tuitmanKBadNorms[g0_, y_Symbol, z_Symbol] := tuitmanKBadNormsMemo[g0, y, z, tragerExtension[]];
tuitmanKBadNormsMemo::usage = "tuitmanKBadNormsMemo[g, y, z, ext] is tuitmanKBadNorms for the constant field of the generators ext (tragerExtension[]), memoised per curve and field.";
tuitmanKBadNormsMemo[g0_, y_Symbol, z_Symbol, ext_List] := tuitmanKBadNormsMemo[g0, y, z, ext] = Module[
  {R = tuitmanKRecord[g0, y, z], K, t, mu, n, kinf, norm, dens, disc, lead, fib, rows, Lm, diffs, out},
  If[R === None, Return[None, Module]];
  K = R["K"]; t = K["t"]; mu = K["mu"]; n = R["n"]; kinf = R["kinf"];
  (* the norm to Q of an element of K (a polynomial in t over Q): numerator
     and denominator, both kept *)
  norm[a_] := With[{v = Together[kc[K, a]]},
    If[v === 0, {0}, With[{nm = Resultant[mu, Expand[Numerator[v]], t]}, {Numerator[nm], Denominator[nm], Denominator[v]}]]];
  dens = Cases[{R["Q"], R["A"], R["del"], R["Winv"], R["r"], R["cst"], R["M"], R["gnum"], R["gden"], R["rfac"], R["rkd"], R["rkg"], mu},
    q_Rational :> Denominator[q], Infinity];
  disc = kc[K, Discriminant[R["g"], y]];
  lead = Coefficient[disc, z, Exponent[disc, z]];
  (* the leading matrix at infinity in the local basis Y^k / z^(k kinf) *)
  rows = Table[With[{dd = Exponent[R["del"][[d]], z],
        dg = Table[If[R["A"][[d, k]] === 0, -Infinity, Exponent[R["A"][[d, k]], z] + (k - 1) kinf], {k, n}]},
      With[{best = Max[dg]}, Table[If[dg[[k]] === best, Coefficient[R["A"][[d, k]], z, Exponent[R["A"][[d, k]], z]], 0], {k, n}]]],
    {d, n}];
  Lm = kc[K, Det[rows]];
  (* the fibre over z = infinity: Sum_j [z^(kinf (n - j))] c_j y^j *)
  fib = Sum[Coefficient[Coefficient[R["g"], y, j], z, kinf (n - j)] y^j, {j, 0, n}];
  diffs = DeleteCases[Flatten[Table[R["lam"][[i, 1]] R["lam"][[j, 2]] - R["lam"][[j, 1]] R["lam"][[i, 2]],
    {i, Length[R["lam"]]}, {j, Length[R["lam"]]}]], 0];
  out = Join[dens, {Discriminant[mu, t]}, norm[lead], norm[Discriminant[R["r"], z]], norm[Lm],
    norm[Discriminant[kc[K, fib], y]], diffs];
  If[MemberQ[out, 0], Return[None, Module]];
  DeleteDuplicates[Abs /@ Select[out, IntegerQ]]];
