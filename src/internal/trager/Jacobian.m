(* ::Package:: *)

(* ========================================================================== *)
(* Jacobian.m -- divisor classes in reduced form: constant-size class         *)
(*               arithmetic for the torsion order and the principal           *)
(*               generator.                                                   *)
(*                                                                            *)
(* The order of a residue divisor delta (TorsionModP.m) is found by testing   *)
(* M delta for M = 1, 2, ..., and the logand is a generator of N delta.  With *)
(* ideals of M delta the sizes grow linearly in M, which is what made the     *)
(* large-order cases time out.  Divisor classes have bounded representatives: *)
(*                                                                            *)
(* Frame.  Put infinity at a point x = a where G has a root of multiplicity e *)
(* prime to m:  x = a + 1/t, Yt = Y t^k (k = Ceiling[M/m]), so                 *)
(*     Yt^m = Gt(t) = t^(k m - M) t^M G(a + 1/t),   deg Gt = k m - e.          *)
(* deg Gt is prime to m, so over t = Infinity there is ONE place P, totally    *)
(* ramified and of degree 1, and for c(t) w_j                                 *)
(*     ord_P(c w_j) = -m deg c + m deg d_j - j deg Gt                         *)
(* exactly (the values are distinct modulo m for distinct j, so in a sum the  *)
(* order is the least order of the terms).                                    *)
(*                                                                            *)
(* Reduced representatives.  Every class of degree 0 is [A - deg(A) P] with A *)
(* effective of degree s <= genus: for D = D_fin + n P of degree 0 take the   *)
(* least s with L(D + s P) != 0; an h in it gives                             *)
(*     D + div(h) = A - s P,   A = div_fin(h) + D_fin >= 0                     *)
(* (Riemann-Roch: s <= genus).  The class is zero iff s = 0.  L(D + s P) is   *)
(* read off a basis of I(-D_fin) in which the leading terms at P are in       *)
(* distinct columns (a Popov form, reducedRows): its element of greatest      *)
(* order at P has order -(n + s).                                             *)
(*                                                                            *)
(* Frame at infinity.  When gcd(deg G, m) = 1 the curve Y^m = G already has   *)
(* ONE place over x = Infinity, totally ramified and rational, and the        *)
(* formula above holds in x itself (Gt = G, deg Gt = deg G prime to m).  It   *)
(* is the frame centre a = Infinity: t = x, Yt = Y, no shift (Combot 2021,    *)
(* ISSAC '21, reduces in the Jacobian of y^m = G on the same base point).     *)
(* It needs no rational root of G -- an irreducible quintic under a square    *)
(* root (Combot's I5, order 29) had no frame and paid for the ideal power of *)
(* 29 delta (8.8 s of 10.3 s) -- and modulo p it exists at every prime of    *)
(* good reduction (the leading coefficient of G is kept), not only at those  *)
(* where G has a root.  The working frame's infinity carries no residue      *)
(* (Shift.m: an unshifted remainder is regular there; a shifted one has      *)
(* deg G = k m, so this frame is not offered), so P is outside every residue *)
(* divisor, as the place over a root of G is.                                 *)
(*                                                                            *)
(* Frame in an extension.  The centre a may be a root of G in an extension  *)
(* of the residue field (FactoredLogands.m: a root of a quadratic factor of  *)
(* G over Q(gamma, a)).  The frame's integral basis then comes from G's      *)
(* squarefree decomposition over Q carried to the frame                       *)
(* (frameBasisFromRational) -- FactorList over Q would read the field's      *)
(* generator as a variable and lose the multiplicities -- and a reduction    *)
(* over a number field divides by det(h) in F[t] instead of by its norm over *)
(* Q (jacReduceAdjugate): at [F : Q] = 16 a reduction took 30-70 s by the    *)
(* norm and takes 0.2 s.                                                      *)
(*                                                                            *)
(* A class is stored as <|"J" -> I(-A), "d" -> deg A, "H" -> {{h, e}, ...}|>  *)
(* with  k delta + div(Prod h^e) = A - d P  (the "H" list -- the principal    *)
(* factors met on the way, a compact representation of the generator -- is   *)
(* kept only when asked).  Sums multiply the J ideals (I(-(A1 + A2)) =        *)
(* I(-A1) I(-A2)) and reduce; no ideal inverse is needed.                     *)
(* ========================================================================== *)

curveBasisOver::usage = "curveBasisOver[F, m, G, t] is the integral basis descriptor of Y^m = G(t) over the field F: curveBasis over Q (and over a number field, the curve being defined over Q), its analogue from the factorisation over GF(p) otherwise.";
curveBasisOver[F_Association, m_Integer, G_, t_Symbol] := If[F["Type"] =!= "GF",
  curveBasis[m, G, t],
  Module[{p = F["p"], Gp = gfMod[G, F["p"]], pairs, d, s, M, delta, mult},
    pairs = Select[FactorList[Gp, Modulus -> p], !FreeQ[#[[1]], t] &];
    d = Table[gfMod[Times @@ (#[[1]]^Floor[i #[[2]]/m] & /@ pairs), p], {i, 0, m - 1}];
    s = Table[rc[F, i D[Gp, t]/(m Gp) - D[d[[i + 1]], t]/d[[i + 1]]], {i, 0, m - 1}];
    M = Exponent[Gp, t];
    delta = Table[Ceiling[i M/m] - Exponent[d[[i + 1]], t], {i, 0, m - 1}];
    mult = Table[
      With[{k = Mod[i + j, m], q = Quotient[i + j, m]},
        {k, gfMod[PolynomialQuotient[gfMod[Gp^q d[[k + 1]], p], gfMod[d[[i + 1]] d[[j + 1]], p], t, Modulus -> p], p]}],
      {i, 0, m - 1}, {j, 0, m - 1}];
    <|"m" -> m, "G" -> Gp, "x" -> t, "deg" -> M, "factors" -> pairs,
      "d" -> d, "s" -> s, "delta" -> delta, "mult" -> mult, "p" -> p|>]];

rootMultiplicity::usage = "rootMultiplicity[F, G, a, x] is the multiplicity of the root a of the polynomial G over F (0 when G(a) != 0).";
rootMultiplicity[F_Association, G_, a_, x_Symbol] := Module[{g = kc[F, G], e = 0, qr},
  While[g =!= 0 && kc[F, g /. x -> a] === 0,
    qr = kDivRem[F, g, x - a, x]; g = qr[[1]]; e++];
  e];

frameRoots::usage = "frameRoots[F, G, m, x] lists the roots a in F of the polynomial G (over Q: rational roots; over GF(p): roots mod p) whose multiplicity is prime to m: the points at which the reduced frame can be centred.";
frameRoots[F_Association, G_, m_Integer, x_Symbol] := Module[{lin},
  lin = Select[
    If[F["Type"] === "GF", FactorList[gfMod[G, F["p"]], Modulus -> F["p"]], tragerFactorList[G]],
    Exponent[#[[1]], x] === 1 && GCD[#[[2]], m] === 1 &];
  kc[F, -Coefficient[#[[1]], x, 0] kInv[F, Coefficient[#[[1]], x, 1]]] & /@ lin];

infinityFrameQ::usage = "infinityFrameQ[F, G, m, x] is True when gcd(deg G, m) = 1 over F: the single place over x = Infinity is totally ramified and rational, and jacFrame[F, m, G, c, x, Infinity] is a reduced frame without a root of G (tragerOption[\"RadicalInfinityFrame\"]).";
infinityFrameQ[F_Association, G_, m_Integer, x_Symbol] :=
  TrueQ[tragerOption["RadicalInfinityFrame"]] && With[{g = kc[F, G]}, g =!= 0 && GCD[Exponent[g, x], m] === 1];

jacFrame::usage = "jacFrame[F, m, G, c, x, a] is the reduced frame centred at x = a (a root of G of multiplicity prime to m; or a = Infinity when gcd(deg G, m) = 1: t = x, Yt = Y, the single place at infinity as P) for the remainder c(x) Y dx on Y^m = G: <|\"B\" -> basis in t, \"N\", \"E\", \"Ep\", \"Bp\" (the remainder c_t(t) Yt dt = (N/E) Yt dt and its residue data in t), \"a\", \"k\", \"t\", \"x\"|>. Residues are invariant under the change of variable, so residue ideals in the frame use the same residues.";
jacFrame[F_Association, m_Integer, G_, c_, x_Symbol, Infinity] := Module[{t = Unique["t"], Gx, Bt, ct, nd, E, g},
  Gx = kc[F, G];
  If[GCD[Exponent[Gx, x], m] =!= 1, throwInternal["jacFrameInfinityRamification", <|"m" -> m, "deg" -> Exponent[Gx, x]|>]];
  Bt = curveBasisOver[F, m, kc[F, Gx /. x -> t], t];
  ct = rc[F, c /. x -> t];
  nd = rcNumDen[F, ct];
  E = kMonic[F, nd[[2]], t];
  g = kGCD[F, E, Bt["G"], t];
  <|"B" -> Bt, "N" -> kc[F, nd[[1]] kInv[F, kLC[F, nd[[2]], t]]], "E" -> E, "Ep" -> kc[F, D[E, t]],
    "Bp" -> kExactQuo[F, E, g, t], "a" -> Infinity, "k" -> 0, "t" -> t, "x" -> x|>];
jacFrame[F_Association, m_Integer, G_, c_, x_Symbol, a_] := Module[{t = Unique["t"], M, k, Gt, Bt, ct, nd, E, g},
  M = Exponent[kc[F, G], x];
  k = Ceiling[M/m];
  Gt = kc[F, t^(k m - M) Expand[t^M (G /. x -> a + 1/t)]];
  (* a centre a in an extension (a root of G over Q(gamma, a), the factored
     logands): Gt has coefficients in F, whose generator FactorList over Q
     would read as a variable -- the multiplicities, which the integral basis
     needs, come from the squarefree decomposition of G over Q instead
     (frameBasisFromRational) *)
  Bt = If[fieldExtQ[F] && !FreeQ[a, F["t"]],
    frameBasisFromRational[F, m, G, x, a, k, t],
    curveBasisOver[F, m, Gt, t]];
  ct = rc[F, -(c /. x -> a + 1/t) t^(-k - 2)];
  nd = rcNumDen[F, ct];
  E = kMonic[F, nd[[2]], t];
  g = kGCD[F, E, Bt["G"], t];
  <|"B" -> Bt, "N" -> kc[F, nd[[1]] kInv[F, kLC[F, nd[[2]], t]]], "E" -> E, "Ep" -> kc[F, D[E, t]],
    "Bp" -> kExactQuo[F, E, g, t], "a" -> a, "k" -> k, "t" -> t, "x" -> x|>];

frameBasisFromRational::usage = "frameBasisFromRational[F, m, G, x, a, k, t] is the integral basis descriptor (curveBasis format) of the frame curve Yt^m = Gt(t) = t^(k m - M) t^M G(a + 1/t), M = deg G, over a number field F containing the centre a: the squarefree decomposition G = c Prod S_e^e over Q is carried to the frame, S_e -> t^(deg S_e) S_e(a + 1/t) (squarefree over F and prime to t), with t of multiplicity k m - M, so the exponents d_i, s_i and the multiplication table are those of curveBasis without a factorisation over F.";
frameBasisFromRational[F_Association, m_Integer, G_, x_Symbol, a_, k_Integer, t_Symbol] := Module[
  {sf, pairs, Gt, M, d, s, delta, mult},
  M = Exponent[G, x];
  sf = Select[FactorSquareFreeList[G], !FreeQ[#[[1]], x] &];
  (* every exponent below m (a normalised radicand); equal exponents merged *)
  pairs = {kMonic[F, kc[F, Expand[t^Exponent[#[[1]], x] (#[[1]] /. x -> a + 1/t)]], t], Mod[#[[2]], m]} & /@ sf;
  pairs = Select[pairs, #[[2]] =!= 0 && kDeg[F, #[[1]], t] > 0 &];
  If[k m - M > 0, AppendTo[pairs, {t, k m - M}]];
  Gt = kc[F, t^(k m - M) Expand[t^M (G /. x -> a + 1/t)]];
  d = Table[kc[F, Times @@ (#[[1]]^Floor[i #[[2]]/m] & /@ pairs)], {i, 0, m - 1}];
  s = Table[rc[F, i D[Gt, t]/(m Gt) - D[d[[i + 1]], t]/d[[i + 1]]], {i, 0, m - 1}];
  delta = Table[Ceiling[i kDeg[F, Gt, t]/m] - kDeg[F, d[[i + 1]], t], {i, 0, m - 1}];
  mult = Table[
    With[{kk = Mod[i + j, m], q = Quotient[i + j, m]},
      {kk, kExactQuo[F, kc[F, Gt^q d[[kk + 1]]], kc[F, d[[i + 1]] d[[j + 1]]], t]}],
    {i, 0, m - 1}, {j, 0, m - 1}];
  <|"m" -> m, "G" -> Gt, "x" -> t, "deg" -> kDeg[F, Gt, t], "factors" -> pairs,
    "d" -> d, "s" -> s, "delta" -> delta, "mult" -> mult|>];

frameToX::usage = "frameToX[fr, expr, Yt, Y] maps an expression in the frame variable t and generator Yt back to x and Y: t -> 1/(x - a), Yt -> Y/(x - a)^k.";
frameToX[fr_Association, expr_, Yt_Symbol, Y_Symbol] /; fr["a"] === Infinity :=
  expr /. {fr["t"] -> fr["x"], Yt -> Y};
frameToX[fr_Association, expr_, Yt_Symbol, Y_Symbol] := With[{x = fr["x"], a = fr["a"]},
  expr /. {fr["t"] -> 1/(x - a), Yt -> Y (x - a)^(-fr["k"])}];

placeOrder::usage = "placeOrder[F, Bt, row, den] is the exact order at the single place P over t = Infinity of the element row/den of the frame basis Bt (Infinity for zero).";
(* A GENERAL record (CurveGeneral.m) in a frame whose infinity is ONE inert    *)
(* place P of degree m (TorsionGeneral.m, generalFrameModP): with the basis   *)
(* normal at infinity, z^(-delta_j) w_j is a local integral basis at P and    *)
(* t is a uniformiser up to a unit, so ord_P(Sum c_j w_j) = -max(deg c_j +     *)
(* delta_j) exactly.  Several columns can attain the maximum: the "leading    *)
(* column" is the FIRST one (a weak Popov pivot, as the native kernel), and  *)
(* pivots distinct, which gives the predictable-degree property needed.       *)
placeOrder[F_Association, Bt_Association, row_List, den_] /; generalCurveQ[Bt] :=
  Module[{t = Bt["x"], dd = kDeg[F, den, Bt["x"]], ds},   (* not t: initialisers are parallel *)
    ds = Table[If[row[[j]] === 0, -Infinity, Exponent[row[[j]], t] + Bt["delta"][[j]]], {j, Bt["m"]}];
    If[Max[ds] === -Infinity, Infinity, -(Max[ds] - dd)]];
placeOrder[F_Association, Bt_Association, row_List, den_] := Module[{t = Bt["x"], m = Bt["m"], dd, ords},
  dd = kDeg[F, den, t];
  ords = Table[
    If[row[[j + 1]] === 0, Infinity,
      -m (Exponent[row[[j + 1]], t] - dd) + m Exponent[Bt["d"][[j + 1]], t] - j Bt["deg"]],
    {j, 0, m - 1}];
  Min[ords]];

leadingColumn::usage = "leadingColumn[F, Bt, row] is the column (0-based) where the order at P of the polynomial row is attained (unique: the orders in different columns differ modulo m).";
leadingColumn[F_Association, Bt_Association, row_List] /; generalCurveQ[Bt] :=
  Module[{t = Bt["x"], ds, mx},
    ds = Table[If[row[[j]] === 0, -Infinity, Exponent[row[[j]], t] + Bt["delta"][[j]]], {j, Bt["m"]}];
    mx = Max[ds];
    If[mx === -Infinity, None, First[Flatten[Position[ds, mx]]] - 1]];
leadingColumn[F_Association, Bt_Association, row_List] := Module[{t = Bt["x"], m = Bt["m"], best = Infinity, col = None, o},
  Do[
    If[row[[j + 1]] =!= 0,
      o = -m Exponent[row[[j + 1]], t] + m Exponent[Bt["d"][[j + 1]], t] - j Bt["deg"];
      If[o < best, best = o; col = j]],
    {j, 0, m - 1}];
  col];

reducedRows::usage = "reducedRows[F, Bt, rows] brings the basis rows (polynomial over F[t]) of a module to a form whose leading terms at P lie in pairwise distinct columns (a Popov form), by repeatedly cancelling the leading term of the row of lower order against a t-multiple of a row with the same leading column. The module is unchanged; afterwards the order at P of Sum p_i row_i is the least order of its terms. Returns the rows.";
(* General record: weak Popov form for the shifted degrees deg c_j + delta_j *)
(* (Mulders-Storjohann): while two rows share a pivot column, cancel the     *)
(* pivot of the one of larger shifted degree by a t-multiple of the other.   *)
reducedRows[F_Association, Bt_Association, rows0_List] /; generalCurveQ[Bt] := Module[
  {t = Bt["x"], R = rows0, n = Length[rows0], cols, degs, clash, i, j, lo, hi, s, f, it = 0, cap, nat},
  If[nativeQ[F],
    nat = FLINT`PolynomialWeakPopovForm[rows0, t, Bt["delta"], "DegreeScale" -> 1, Sequence @@ nativeOpts[F]];
    If[ListQ[nat], Return[nat]]];
  cap = 4 (Total[Exponent[#, t] & /@ Select[Flatten[rows0], # =!= 0 &]] + n) + 200;
  While[True,
    If[++it > cap, throwInternal["reducedRowsCap"]];
    cols = leadingColumn[F, Bt, #] & /@ R;
    clash = SelectFirst[Subsets[Range[n], {2}], cols[[#[[1]]]] =!= None && cols[[#[[1]]]] === cols[[#[[2]]]] &, None];
    If[clash === None, Break[]];
    {i, j} = clash;
    degs = -placeOrder[F, Bt, #, 1] & /@ R[[{i, j}]];
    {lo, hi} = If[degs[[1]] >= degs[[2]], {i, j}, {j, i}];
    s = Abs[degs[[1]] - degs[[2]]];
    With[{c = cols[[i]] + 1},
      f = kc[F, kLC[F, R[[lo, c]], t] kInv[F, kLC[F, R[[hi, c]], t]]];
      R[[lo]] = kc[F, #] & /@ (R[[lo]] - f t^s R[[hi]])]];
  R];

reducedRows[F_Association, Bt_Association, rows0_List] := Module[
  {t = Bt["x"], R = rows0, n = Length[rows0], cols, ords, clash, i, j, lo, hi, s, f, it = 0, cap, nat},
  (* the order at P of c w_j is -(m deg c + shift_j), shift_j = -m deg d_j + j deg G: *)
  (* the native kernel runs the same reduction on those shifted degrees            *)
  If[nativeQ[F],
    nat = FLINT`PolynomialWeakPopovForm[rows0, t,
      Table[-Bt["m"] Exponent[Bt["d"][[j + 1]], t] + j Bt["deg"], {j, 0, Bt["m"] - 1}],
      "DegreeScale" -> Bt["m"], Sequence @@ nativeOpts[F]];
    If[ListQ[nat], Return[nat]]];
  cap = 4 (Total[Exponent[#, t] & /@ Select[Flatten[rows0], # =!= 0 &]] + n) + 200;
  While[True,
    If[++it > cap, throwInternal["reducedRowsCap"]];
    cols = leadingColumn[F, Bt, #] & /@ R;
    clash = SelectFirst[Subsets[Range[n], {2}], cols[[#[[1]]]] === cols[[#[[2]]]] &, None];
    If[clash === None, Break[]];
    {i, j} = clash;
    ords = placeOrder[F, Bt, #, 1] & /@ R[[{i, j}]];
    (* lo: the row of lower order (larger pole); cancel its leading term *)
    {lo, hi} = If[ords[[1]] <= ords[[2]], {i, j}, {j, i}];
    s = (Max[ords] - Min[ords])/Bt["m"];
    With[{c = cols[[i]] + 1},
      f = kc[F, kLC[F, R[[lo, c]], t] kInv[F, kLC[F, R[[hi, c]], t]]];
      R[[lo]] = kc[F, #] & /@ (R[[lo]] - f t^s R[[hi]])]];
  R];

idealNormDegree::usage = "idealNormDegree[F, B, I] is the degree of the divisor of the fractional ideal I = M/den: deg det M - m deg den.";
idealNormDegree[F_Association, B_Association, I_Association] :=
  kDeg[F, Times @@ Diagonal[I["M"]], B["x"]] - B["m"] kDeg[F, I["den"], B["x"]];

elementInverse::usage = "elementInverse[F, B, h] is {num, den, det} with 1/h = num/den: num the first row of the adjugate of the multiplication matrix of h times the norm cofactor, den the norm of h over the prime field (h with polynomial coordinates), and det the determinant of the multiplication matrix of h (the norm of h down to F[x]).";
elementInverse[F_Association, B_Association, h_List] := Module[{x = B["x"], M, det, adj1, nrm, cof, nat},
  (* the multiplication matrix of h: rows w_k h, formed by the kernel itself *)
  nat = If[nativeQ[F], FLINT`PolynomialDetAdjugate[IdentityMatrix[B["m"]], x,
    "Products" -> {{h}, productsTable[B]}, Sequence @@ nativeOpts[F]], None];
  If[ListQ[nat],
    det = nat[[1]]; adj1 = nat[[2, 1]],
    M = Table[afTimesPoly[F, B, afUnit[B, k], h], {k, 0, B["m"] - 1}];
    det = kc[F, Det[M]];
    adj1 = If[B["m"] === 1, {1}, Table[kc[F, (-1)^(1 + j) Det[Drop[M, {j}, {1}]]], {j, B["m"]}]]];
  If[det === 0, throwInternal["elementInverseZero"]];
  nrm = kMonic[F, kNorm[F, det], x];
  (* over a prime field the norm is det itself: the cofactor is a constant *)
  cof = If[fieldExtQ[F], kExactQuo[F, nrm, det, x], kInv[F, kLC[F, det, x]]];
  {kc[F, # cof] & /@ adj1, nrm, det}];

jacReduce::usage = "jacReduce[F, Bt, J, n, track] reduces the degree-0 divisor D = D_fin + n P, given J = I(-D_fin): it returns {Jnew, s, h} with D + div(h) = A - s P, A >= 0 of degree s, Jnew = I(-A) = h^(-1) J, and h (coordinates over F[t], divided by J's denominator) the element of greatest order at P in J (None unless track, default True).";
jacReduce[F_Association, Bt_Association, J_Association, n_Integer, track_ : True] := Module[
  {t = Bt["x"], rows, ords, best, h, s, inv, newRows, D, Jn},
  rows = reducedRows[F, Bt, J["M"]];
  ords = placeOrder[F, Bt, #, J["den"]] & /@ rows;
  best = First[Ordering[ords, -1]];
  s = -ords[[best]] - n;
  If[s < 0, throwInternal["jacReduceNegativeDegree", <|"s" -> s|>]];
  (* several places at infinity (a split frame): an element of unit leading
     part, so that A has no part at infinity (jacUnitLeadingRow) *)
  If[KeyExistsQ[Bt, "infUnit"],
    With[{ul = jacUnitLeadingRow[F, Bt, rows]},
      rows = {ul[[1]]}; best = 1; s += ul[[2]]]];
  (* h itself is needed only for the principal factors (track) *)
  h = If[TrueQ[track], rc[F, #/J["den"]] & /@ rows[[best]], None];
  (* Jnew = h^(-1) J: rows of J times the adjugate of the polynomial part of h. *)
  (* With inv = nrm/h, Mult(h) Mult(inv) = nrm Id, so det Mult(inv) =          *)
  (* nrm^m/det Mult(h), and the new numerator module has determinant          *)
  (* det(J) nrm^m/det: the Hermite form is taken modulo it (entries of bounded *)
  (* degree; over a number field plain hnf grows them through the elimination;*)
  (* over GF(p) coefficients cannot grow and plain hnf is cheaper).           *)
  (* over a number field the inverse through the norm (elementInverse) has a
     denominator of degree [F : Q] deg det over Q: an extension of degree 16
     made every reduction 30-70 s (the factored logands, FactoredLogands.m).
     h^(-1) J is integral, so it is HNF(M adj(h)) / det(h) exactly, with
     det(h) in F[t] and the Hermite form taken modulo det(M) det(h)^(m-1):
     no norm at all (jacReduceAdjugate) *)
  If[F["Type"] === "NF" && TrueQ[tragerOption["ReduceByAdjugate"]],
    Jn = jacReduceAdjugate[F, Bt, J, kc[F, #] & /@ rows[[best]]];
    If[Jn =!= None, Return[{Jn, s, h}, Module]]];
  inv = elementInverse[F, Bt, kc[F, #] & /@ rows[[best]]];
  D = If[F["Type"] === "NF",
    kc[F, (Times @@ Diagonal[J["M"]]) kExactQuo[F, kc[F, inv[[2]]^Bt["m"]], inv[[3]], t]], None];
  Jn = nativeIdeal[F, Bt, J["M"], {inv[[1]]}, D, inv[[2]]];
  If[Jn === None,
    newRows = afTimesPoly[F, Bt, #, inv[[1]]] & /@ J["M"];
    Jn = idealReduce[F, Bt, <|"M" -> If[D =!= None, hnfModDet[F, newRows, t, D], hnf[F, newRows, t]],
      "den" -> inv[[2]]|>]];
  {Jn, s, h}];

tragerOption["ReduceByAdjugate"] = True;
jacReduceAdjugate::usage = "jacReduceAdjugate[F, Bt, J, hp] is the ideal h^(-1) J of jacReduce over a number field F, h = hp/den(J) with hp the polynomial row of J of greatest order at P: J = M/den, so h^(-1) J = M adj(hp)/det(hp), det(hp) = det Mult(hp) in F[t]. H, the Hermite form of the rows of M times adj(hp) (the plain native form: a modulus costs more to expand than the form), is det(hp) h^(-1) J; with g the gcd over F[t] of the monic det(hp) and every entry of H, h^(-1) J = (H/g)/(det(hp)/g) in lowest terms. The denominator det(hp)/g is the support of the poles of the reduced divisor A; when it has rational coefficients this is the canonical form <|\"M\" -> H/g, \"den\" -> det(hp)/g|> without any norm, otherwise the rows H/g are brought over the least multiple of det(hp)/g in Q[t] (the squarefree part of its norm: degree [F : Q] deg(det(hp)/g) at most, where the norm route paid [F : Q] deg det(hp)). None when the kernels decline (the caller then takes the norm route; tragerOption[\"ReduceByAdjugate\"]).";
jacReduceAdjugate[F_Association, Bt_Association, J_Association, hp_List] := Module[
  {t = Bt["x"], m = Bt["m"], nat, det, adj1, dm, H, g, rem, M, nrm, cof},
  If[!nativeQ[F], Return[None, Module]];
  nat = FLINT`PolynomialDetAdjugate[IdentityMatrix[m], t, "Products" -> {{hp}, productsTable[Bt]}, Sequence @@ nativeOpts[F]];
  If[!ListQ[nat], Return[None, Module]];
  det = nat[[1]]; adj1 = nat[[2, 1]];
  If[det === 0, throwInternal["elementInverseZero"]];
  dm = kMonic[F, det, t];
  (* the plain native Hermite form: the modulus det(M) det(hp)^(m-1) costs
     more to expand over F than the form itself (4 s against 0.04 s at
     [F : Q] = 16) *)
  H = nativeIdeal[F, Bt, J["M"], {adj1}, None, 1];
  If[H === None || H["den"] =!= 1, Return[None, Module]];
  g = dm;
  Do[If[kDeg[F, g, t] > 0 && e =!= 0, g = kGCD[F, g, kc[F, e], t]], {e, Flatten[H["M"]]}];
  rem = kMonic[F, kExactQuo[F, dm, g, t], t];
  M = Map[kExactQuo[F, kc[F, #], g, t] &, H["M"], {2}];
  If[FreeQ[rem, F["t"]], Return[<|"M" -> M, "den" -> rem|>, Module]];
  (* the poles of A over F: the denominator over Q is the least multiple of
     rem in Q[t] -- the squarefree part of its norm when rem is squarefree
     (the norm of a squarefree rem is a product of powers of the minimal
     polynomials of its roots), the norm itself otherwise -- and the rows are
     brought to it by the cofactor, the canonical lowest terms by the kernel *)
  nrm = kMonic[F, kNorm[F, rem], t];
  If[kDeg[F, kGCD[F, rem, kc[F, D[rem, t]], t], t] === 0,
    nrm = Expand[Together[nrm/PolynomialGCD[nrm, D[nrm, t]]]]];
  cof = kExactQuo[F, nrm, rem, t];
  nativeIdeal[F, Bt, M, {PadRight[{cof}, m]}, None, nrm]];

(* A split frame (TorsionGeneral.m, generalFrameModPSplit): over u = infinity *)
(* lie several places P_i, all unramified, and D_inf = Sum_i P_i.  The basis  *)
(* is normal at infinity, so the shifted degree of an element is its order    *)
(* min_i ord_P_i, and the least s with L(D + s D_inf) != 0 is still read off  *)
(* the reduced rows: the zero test (s = 0) is exact as before.  But an h      *)
(* attaining it may have ord_P_i(h) > -(n + s) at some P_i, leaving a part    *)
(* Sum t_i P_i at infinity that the representation [A - d D_inf] cannot hold.*)
(* Its leading vector at infinity is the class of u^(-key) h in               *)
(* O_inf/v O_inf = GF(p)[y]/(g(b, y)) = Prod_i GF(P_i): ord_P_i(h) = -key at   *)
(* every P_i exactly when that class is a unit.  The leading vectors at a     *)
(* level K are the span of those of the rows of key <= K (predictable degree),*)
(* a subspace that is either inside one maximal ideal or not covered by the   *)
(* < p + 1 of them (p > m); at K = max key it is all of O_inf/v and holds 1.  *)
(* So a unit-leading element exists at some K >= the least key, found by     *)
(* trying candidates and, at the top level, solving for the class 1.  Then    *)
(* D + div(h) = A - (s + K - minkey) D_inf with A >= 0 finite: the class      *)
(* representation of the single-place frame, with d possibly above the least  *)
(* s.  That is harmless: d = 0 still holds exactly when the least s is 0      *)
(* (then L(D) is spanned by the inverse of a generator of D, whose leading    *)
(* part is a unit, so K = minkey), and the degrees stay bounded by the spread *)
(* of the keys.                                                               *)
jacUnitLeadingRow::usage = "jacUnitLeadingRow[F, Bt, rows] is {h, extra} for a reduced row basis (reducedRows) of a module over the split frame Bt (\"infUnit\", generalFrameModPSplit): h a polynomial row of the module whose leading vector at infinity is a unit of O_inf/v O_inf (so it has the same order at every place over infinity), of key minkey + extra, extra >= 0 the least level above the least key at which one was found.";
jacUnitLeadingRow[F_Association, Bt_Association, rows_List] := Module[
  {t = Bt["x"], iu = Bt["infUnit"], m = Bt["m"], yv, kl, keys, es, lev, cand, unitQ, try, lam, found = None, K, mk, sol, nc},
  yv = iu["y"];
  kl = rowLeadAtInfinity[F, #, Bt["delta"], t] & /@ rows;
  keys = First /@ kl;
  (* the leading vectors in the power basis of O_inf/v, as polynomials in y
     over F (GF(p), or GF(p^f) for a residue field reduced at a prime of
     degree f: the record is over GF(p) and its data are elements of either) *)
  es = kc[F, (#[[2]] . iu["T"]) . (yv^Range[0, m - 1])] & /@ kl;
  unitQ[e_] := e =!= 0 && kDeg[F, kGCD[F, e, iu["ginf"], yv], yv] === 0;
  mk = Min[keys];
  Do[
    If[found =!= None, Break[]];
    K = lev;
    cand = Select[Range[Length[rows]], keys[[#]] <= K &];
    nc = Length[cand];
    (* the rows themselves, then combinations on the moment curve (any nc of
       its points are independent, so a proper subspace holds at most nc - 1:
       with fewer maximal ideals than points tried, a unit is met when the span
       is not inside one of them) *)
    try = Join[UnitVector[nc, #] & /@ Range[nc], Table[c^Range[0, nc - 1], {c, 1, Min[F["p"] - 1, m nc + 1]}]];
    lam = SelectFirst[try, unitQ[kc[F, # . es[[cand]]]] &, None];
    (* at the top level the leading vectors span O_inf/v: solve for 1 *)
    If[lam === None && K === Max[keys],
      sol = kSolveVector[F, Table[PadRight[CoefficientList[es[[i]], yv], m], {i, cand}], UnitVector[m, 1]];
      If[ListQ[sol] && unitQ[kc[F, sol . es[[cand]]]], lam = sol]];
    If[lam =!= None,
      found = {kc[F, #] & /@ Sum[If[lam[[a]] === 0, 0, lam[[a]] t^(K - keys[[cand[[a]]]]) rows[[cand[[a]]]]], {a, nc}],
               K - mk}],
    {lev, mk, Max[keys]}];
  If[found === None, throwInternal["jacUnitLeadingRowNone", <|"keys" -> keys|>]];
  found];

jacClass::usage = "jacClass[F, Bt, J, n, track] is the reduced class of the degree-0 divisor D_fin + n P with J = I(-D_fin): <|\"J\" -> I(-A), \"d\" -> deg A, \"H\" -> {{h, 1}} or {}|> (H kept when track is True).";
jacClass[F_Association, Bt_Association, J_Association, n_Integer, track_ : False] := Module[{r = jacReduce[F, Bt, J, n, track]},
  <|"J" -> r[[1]], "d" -> r[[2]], "H" -> If[TrueQ[track], {{r[[3]], 1}}, {}]|>];

jacWithGenerators::usage = "jacWithGenerators[F, Bt, c] adds to the class c a verified two-generator form of its J ideal (key \"gens\"), used by jacAdd when c is the second summand: worth it for an addend used repeatedly (the stepping in jacOrder).";
jacWithGenerators[F_Association, Bt_Association, c_Association] := Module[{g = twoGenerators[F, Bt, c["J"]]},
  If[g === None, c, Join[c, <|"gens" -> g|>]]];

jacZeroQ::usage = "jacZeroQ[c] is True for the zero class (reduced degree 0).";
jacZeroQ[c_Association] := c["d"] === 0;

jacAdd::usage = "jacAdd[F, Bt, c1, c2, track] is the reduced class of c1 + c2: the J ideals multiply (I(-(A1 + A2)) = I(-A1) I(-A2)) and the sum A1 + A2 - (d1 + d2) P is reduced. With track, H collects the principal factors: (k1 + k2) delta + div(Prod h^e) = A - d P.";
jacAdd[F_Association, Bt_Association, c1_Association, c2_Association, track_ : False] := Module[{J, r, H, g},
  (* a two-generator form of the second summand, when it carries one       *)
  (* (jacWithGenerators), makes the product 2m element products, not m^2   *)
  g = Lookup[c2, "gens", None];
  J = If[g === None, idealTimes[F, Bt, c1["J"], c2["J"]],
    idealTimesGenerators[F, Bt, c1["J"], {g[[1]], c2["J"]["den"]}, g[[2]]]];
  r = jacReduce[F, Bt, J, -(c1["d"] + c2["d"]), track];
  H = If[TrueQ[track], mergeFactors[Join[c1["H"], c2["H"], {{r[[3]], 1}}]], {}];
  <|"J" -> r[[1]], "d" -> r[[2]], "H" -> H|>];

mergeFactors::usage = "mergeFactors[H] combines the entries {h, e} of H with identical h, dropping exponent 0.";
mergeFactors[H_List] := Select[{#[[1, 1]], Total[#[[All, 2]]]} & /@ GatherBy[H, First], #[[2]] =!= 0 &];

jacMultiple::usage = "jacMultiple[F, Bt, c, N, track] is the class N c (N >= 1) by doubling and adding.";
jacMultiple[F_Association, Bt_Association, c_Association, N_Integer?Positive, track_ : False] := Module[
  {bits = IntegerDigits[N, 2], acc},
  acc = c;
  Do[
    acc = jacAdd[F, Bt, acc, acc, track];
    If[b === 1, acc = jacAdd[F, Bt, acc, c, track]],
    {b, Rest[bits]}];
  acc];

jacKey::usage = "jacKey[c] is a canonical key of the class c: with a single place P of degree 1 at infinity and a Popov-reduced basis, the space L(D + s P) at the least s is one-dimensional (only one basis row can attain the greatest order, the orders of different columns being distinct modulo m), so the reduced representative A is unique and the Hermite form of I(-A) identifies the class.";
jacKey[c_Association] := {c["d"], c["J"]["M"], c["J"]["den"]};

jacOrder::usage = "jacOrder[F, Bt, c, bound] is the least M >= 1 with M c = 0, M <= bound (a Decline otherwise): baby-step giant-step on the canonical keys (about 2 Sqrt[bound] class additions), then the least divisor of the multiple found that still annihilates c.";
jacOrder[F_Association, Bt_Association, c0_Association, bound_Integer] := Module[
  {c = jacWithGenerators[F, Bt, c0]},
  jacOrderGens[F, Bt, c, bound]];

jacOrderGens::usage = "jacOrderGens[F, Bt, c, bound] is jacOrder for a class already carrying its two generators.";
jacOrderGens[F_Association, Bt_Association, c_Association, bound_Integer] := Module[
  {k, baby, acc, step, M0 = None, i = 0, jj = 1, key, found = None},
  If[jacZeroQ[c], Return[1]];
  (* Small orders are the common case: step linearly first. *)
  acc = c;
  Do[
    acc = jacAdd[F, Bt, acc, c];
    If[jacZeroQ[acc], found = jj; Break[]],
    {jj, 2, Min[bound, 24]}];
  If[found =!= None, Return[found]];
  (* unreachable from the pipeline (there bound <= 24 is the Weil bound, at
     least the order, and the linear steps found it); the contract of
     jacOrder for a caller's own small bound *)
  If[bound <= 24, throwDecline["torsion order search bound reached", <|"Bound" -> bound|>]];
  k = Ceiling[Sqrt[N[bound]]] + 1;
  (* baby steps: j c for j = 1..k; a zero on the way is the order *)
  baby = <||>; acc = c;
  While[found === None && jj <= k,
    If[jacZeroQ[acc], found = jj,
      key = jacKey[acc];
      If[!KeyExistsQ[baby, key], baby[key] = jj];
      If[jj < k, acc = jacAdd[F, Bt, acc, c]];
      jj++]];
  If[found =!= None, Return[found]];
  (* giant steps: i k c; a match with j c gives (i k - j) c = 0 *)
  step = jacWithGenerators[F, Bt, acc]; acc = step; i = 1;
  While[M0 === None,
    If[i k > bound + k, throwDecline["torsion order search bound reached", <|"Bound" -> bound|>]];
    key = jacKey[acc];
    Which[
      jacZeroQ[acc], M0 = i k,
      KeyExistsQ[baby, key] && i k - baby[key] > 0, M0 = i k - baby[key],
      True, i++; acc = jacAdd[F, Bt, acc, step]]];
  jacMinimalOrder[F, Bt, c, M0]];

jacMinimalOrder::usage = "jacMinimalOrder[F, Bt, c, M0] is the order of c given that M0 c = 0: M0 with every prime factor removed while the result still annihilates c.";
jacMinimalOrder[F_Association, Bt_Association, c_Association, M0_Integer] := Module[{M = M0},
  Do[
    While[Mod[M, pr] === 0 && M > 1 && jacZeroQ[jacMultiple[F, Bt, c, M/pr]], M = M/pr],
    {pr, First /@ FactorInteger[M0]}];
  M];
