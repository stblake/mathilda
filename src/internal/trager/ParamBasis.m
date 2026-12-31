(* ::Package:: *)

(* ========================================================================== *)
(* ParamBasis.m -- the integral basis of a general plane curve over           *)
(*                 k = Q(params), by Round 2 (Trager's thesis, Ch 2; the     *)
(*                 Pohst-Zassenhaus idealiser iteration).                     *)
(*                                                                            *)
(* The general-curve engine (CurveGeneral.m) takes its finite integral basis  *)
(* from the van Hoeij kernel (src/alg_curves), which works over Q, GF(p) and  *)
(* number fields.  Over Q(params) it has none, so every compositum and nested *)
(* radical the Kummer and Unnest routes could not take declined.  Van Hoeij's *)
(* method needs Puiseux expansions over residue fields of k; Round 2 needs    *)
(* only linear algebra over them, and those fields are exactly the residue    *)
(* fields k[t]/(q) the round-2 native kernels support (ff_fnx_ctx_init_param, *)
(* TRAGER_PARAMETERS.md section 10).                                          *)
(*                                                                            *)
(* Setting.  A = k[z], g in A[y] monic of degree n, separable; L = k(z)[y]/(g).*)
(* An order is an A-lattice O in L containing A[y] that is a ring; it is      *)
(* stored as M (n x n over A, upper triangular, the rows the coordinates of   *)
(* its basis on 1, y, ..., y^(n-1)) and a denominator d in A:                 *)
(*     b_i = (Sum_j M[[i, j]] y^(j-1)) / d.                                   *)
(* Start: O = A[y] (M = Id, d = 1).                                           *)
(*                                                                            *)
(* For each irreducible q of A with q^2 | disc_y(g) (Gauss: the irreducible   *)
(* factors of the numerator in Q[z, params] that involve z), repeat:          *)
(*   1. the q-radical J = rad(q O) = {v in O : Tr(v u) = 0 mod q, u in O}.    *)
(*      O/qO is a finite algebra over the field k_q = A/(q) of characteristic *)
(*      0; its trace form is the reduction of T = (Tr(b_i b_j)), and in       *)
(*      characteristic 0 the radical of the trace form is the nilradical      *)
(*      (Dickson).  So J = q O + the lifts of the kernel of T mod q.          *)
(*   2. the idealiser O' = End(J) = {v in L : v J in J}.  qO in J in O gives   *)
(*      End(J) in (1/q) O, and End(J) = (1/q) (qJ : J) with                   *)
(*      (qJ : J) = {u in O : u J in q J}: u = Sum c_i b_i with the J-          *)
(*      coordinates of Sum_i c_i b_i j_k zero mod q for every basis element   *)
(*      j_k of J -- again a kernel over k_q.                                  *)
(*   3. O' = O (the kernel of step 2 is zero mod q) means O is q-maximal: an  *)
(*      order is maximal at q iff it equals the idealiser of its q-radical    *)
(*      (Pohst-Zassenhaus; Cohen, A Course in Computational Algebraic Number  *)
(*      Theory, Thm 6.1.3, whose proof uses only that A is a PID).  Also      *)
(*      v_q(disc O) <= 1 means q-maximal (disc O = disc(Obar) [Obar : O]^2).  *)
(*      Otherwise O <- O', whose index over O is a positive power of q, so    *)
(*      the loop ends after at most v_q(disc g)/2 rounds.                     *)
(* Primes q with v_q(disc g) <= 1 need nothing.  The result is the integral   *)
(* closure of A in L -- certified by construction, not by a specialisation:   *)
(* every step is exact arithmetic over k and k_q.                             *)
(*                                                                            *)
(* Output: {N, D} as generalCurveData returns it (N[[i, j]] the coefficient   *)
(* of y^(j-1) in the numerator of w_(i-1), D the denominators), with the one  *)
(* common denominator d for every row.                                        *)
(* ========================================================================== *)

tragerOption["ParamIntegralBasis"] = True;
tragerOption["ParamResidueNorm"] = True;     (* GeneralPipeline.m, generalResidueNorm: the native characteristic polynomial over Q(params)[x] *)

paramIntegralBasisData::usage = "paramIntegralBasisData[g, y, z, F] is the integral basis of the curve g(z, y) = 0 over F = Q(params) (fieldFn, with or without an algebraic extension), g monic in y up to a scalar, computed by Round 2 (see ParamBasis.m): {N, D} with N[[i, j]] the coefficient of y^(j-1) in the numerator of the i-th basis element and D the common denominator repeated. Throws a decline when g is not monic in y over F[z] or tragerOption[\"ParamIntegralBasis\"] is False.";

paramReduceY::usage = "paramReduceY[F, cl, h, z] reduces the coefficient list cl (in y, constant term first) modulo the monic g = y^n + Sum h[[j+1]] y^j: the n coordinates over F(z), each canonical (rc).";
paramReduceY[F_Association, cl0_List, h_List, z_Symbol] := Module[{cl = cl0, n = Length[h], top},
  Do[
    top = cl[[k + 1]];
    If[top =!= 0,
      Do[cl[[k - n + j + 1]] = cl[[k - n + j + 1]] - top h[[j + 1]], {j, 0, n - 1}];
      cl[[k + 1]] = 0],
    {k, Length[cl] - 1, n, -1}];
  rc[F, #] & /@ PadRight[Take[cl, Min[n, Length[cl]]], n]];

paramPolyTimes::usage = "paramPolyTimes[u, v] is the coefficient list of the product of the polynomials (in y) with coefficient lists u and v.";
paramPolyTimes[u_List, v_List] := Table[
  Sum[u[[i + 1]] v[[k - i + 1]], {i, Max[0, k - Length[v] + 1], Min[k, Length[u] - 1]}],
  {k, 0, Length[u] + Length[v] - 2}];

paramUpperSolve::usage = "paramUpperSolve[F, M, u] is the row vector c over F(z) with c.M = u, M upper triangular and invertible.";
paramUpperSolve[F_Association, M_List, u_List] := Module[{n = Length[u], c = ConstantArray[0, Length[u]]},
  Do[c[[j]] = rc[F, (u[[j]] - Sum[c[[i]] M[[i, j]], {i, 1, j - 1}])/M[[j, j]]], {j, n}];
  c];

kNullSpaceRight::usage = "kNullSpaceRight[F, A] is a basis of {c : A.c = 0} over the field F (A a scalar matrix, a list of rows).";
kNullSpaceRight[F_Association, A_List] := Module[{ech, R, piv, ncol, free, P, PA, ker},
  If[A === {}, Return[{}]];
  (* a tall system (the n^2 x n one of the idealiser): the kernel of P.A for a
     fixed integer P with n + 2 rows contains that of A; it is the kernel of A
     when every one of its basis vectors v has A.v = 0 (if ker(P.A) were
     larger, some basis vector would fail), else the elimination on A runs *)
  ncol = Length[First[A]];
  If[Length[A] > ncol + 2,
    P = Table[Mod[37 i + 101 j + i j, 19] - 9, {i, ncol + 2}, {j, Length[A]}];
    PA = Map[kc[F, #] &, P . A, {2}];
    ker = kNullSpaceRight[F, PA];
    If[AllTrue[ker, Function[v, AllTrue[A, kc[F, # . v] === 0 &]]], Return[ker, Module]]];
  ech = kRowEchelon[F, A, False];
  R = ech[[1]]; piv = ech[[2]]; ncol = Length[First[A]];
  free = Complement[Range[ncol], piv];
  Table[
    Module[{v = ConstantArray[0, ncol]},
      v[[f]] = 1;
      Do[v[[piv[[r]]]] = kc[F, -R[[r, f]]], {r, Length[piv]}];
      v],
    {f, free}]];

paramQValuation::usage = "paramQValuation[F, p, q, z] is the multiplicity of q in the nonzero polynomial p over F[z].";
paramQValuation[F_Association, p0_, q_, z_Symbol] := Module[{p = kc[F, p0], v = 0, dr},
  If[p === 0, Return[Infinity]];
  While[kDeg[F, p, z] >= kDeg[F, q, z],
    dr = kDivRem[F, p, q, z];
    If[dr[[2]] =!= 0, Break[]];
    p = dr[[1]]; v++];
  v];

paramIntegralBasisData[g0_, y_Symbol, z_Symbol, F_Association] := Module[
  {g, n, lc, h, s, S, disc, primes, M, d, vdisc, step},
  If[!TrueQ[tragerOption["ParamIntegralBasis"]],
    throwDecline["integralBasis over Q(parameters) (tragerOption[\"ParamIntegralBasis\"] -> False)"]];
  g = kc[F, Expand[g0]];
  n = Exponent[g, y];
  lc = kc[F, Coefficient[g, y, n]];
  If[!fieldScalarQ[F, lc] || !FreeQ[lc, z],
    throwDecline["integralBasis over Q(parameters): the curve is not monic in y"]];
  If[lc =!= 1, g = kc[F, g kInv[F, lc]]];
  h = Table[kc[F, Coefficient[g, y, j]], {j, 0, n - 1}];
  If[!AllTrue[h, PolynomialQ[#, z] &],
    throwDecline["integralBasis over Q(parameters): coefficients not polynomial in the curve variable"]];
  (* power sums s_m of the roots of g in y (Newton), m = 0 .. 2n - 2 *)
  s = ConstantArray[0, 2 n - 1];
  s[[1]] = n;
  Do[s[[m + 1]] = kc[F, -(If[m <= n, m h[[n - m + 1]], 0] +
       Sum[h[[n - i + 1]] s[[m - i + 1]], {i, 1, Min[m - 1, n]}])],
    {m, 1, 2 n - 2}];
  S = Table[s[[k + l - 1]], {k, n}, {l, n}];
  (* the primes with v_q(disc) >= 2 *)
  disc = Together[Discriminant[g, y]];
  If[disc === 0, throwDecline["integralBasis over Q(parameters): the curve is not separable"]];
  M = IdentityMatrix[n]; d = 1;
  (* over an algebraic extension of Q(params): one squarefree q for all the
     primes at once, the kernels mod q as lattices over F[z] -- nothing is
     factored over F and no residue field F[t]/(q) is formed (see below) *)
  If[fieldExtQ[F],
    disc = kc[F, Numerator[disc]];
    If[disc === 0, throwDecline["integralBasis over Q(parameters): the curve is not separable"]];
    While[True,
      With[{q = paramSquareSupport[F, paramOrderDiscriminant[F, disc, M, d, z], z]},
        If[kDeg[F, q, z] <= 0, Break[]];
        step = paramRound2LatticeStep[F, M, d, h, S, q, z]];
      If[step === None, Break[]];
      {M, d} = step];
    Return[{M, ConstantArray[d, n]}, Module]];
  primes = Select[FactorList[Numerator[disc]], !FreeQ[#[[1]], z] && #[[2]] >= 2 &];
  Do[
    Module[{q = kMonic[F, kc[F, pr[[1]]], z], e = pr[[2]], done = False, it = 0},
      While[!done,
        it++;
        If[it > e + 1, throwInternal["paramIntegralBasisNoProgress", <|"q" -> q|>]];
        (* v_q(disc O) = v_q(disc g) - 2 v_q(d^n / det M) *)
        vdisc = e - 2 (n paramQValuation[F, d, q, z] -
          Total[paramQValuation[F, #, q, z] & /@ Diagonal[M]]);
        If[vdisc <= 1, done = True; Break[]];
        Module[{res = paramRound2Step[F, M, d, h, S, q, y, z]},
          If[res === None, done = True,
            {M, d} = res]]]],
    {pr, primes}];
  {M, ConstantArray[d, n]}];

(* -------------------------------------------------------------------------- *)
(* Round 2 over F = Q(params)(alpha), without residue fields.                 *)
(*                                                                            *)
(* Both kernels of a step are lattices {u in A^r : u T = 0 mod q}, A = F[z].   *)
(* Such a lattice contains q A^r, and it is the last block of the Hermite     *)
(* form of                                                                    *)
(*     [ T    I ]                                                             *)
(*     [ q I  0 ]                                                             *)
(* (the rows whose first block vanishes), so F[z]-arithmetic suffices and q    *)
(* may be any SQUAREFREE polynomial: A/(q) is then a product of fields k_p,    *)
(* p | q, and the q-radical and the idealiser of the q-radical are the        *)
(* products (Chinese remainders) of those at the p.  The step returns the     *)
(* order itself iff it is maximal at every p | q.  q is the product of the    *)
(* primes whose square divides disc(O) = disc(g) (det M)^2 / d^(2 n); each    *)
(* step that changes the order lowers deg disc(O) by at least 2.              *)
(* -------------------------------------------------------------------------- *)

paramOrderDiscriminant::usage = "paramOrderDiscriminant[F, disc, M, d, z] is the discriminant disc (det M)^2 / d^(2 n) of the order with basis rows M (upper triangular) over d, disc that of the power basis: a polynomial over F[z].";
paramOrderDiscriminant[F_Association, disc_, M_List, d_, z_Symbol] :=
  kExactQuo[F, kc[F, disc Fold[kc[F, #1 #2] &, 1, Diagonal[M]]^2], kc[F, d^(2 Length[M])], z];

paramSquareSupport::usage = "paramSquareSupport[F, p, z] is the monic squarefree product of the irreducible factors of the nonzero polynomial p over F[z] whose square divides p (1 when p is squarefree).";
paramSquareSupport[F_Association, p_, z_Symbol] := Module[{g = kGCD[F, p, D[p, z], z]},
  If[kDeg[F, g, z] <= 0, Return[1, Module]];
  kMonic[F, kExactQuo[F, g, kGCD[F, g, D[g, z], z], z], z]];

paramKernelLattice::usage = "paramKernelLattice[F, T, q, z] is the basis (Hermite form) of the lattice {u : u.T = 0 mod q} over F[z], T an r x c polynomial matrix.";
paramKernelLattice[F_Association, T0_List, q_, z_Symbol] := Module[{r = Length[T0], c = Length[First[T0]], T, H},
  T = Map[kRem[F, kc[F, #], q, z] &, T0, {2}];
  If[AllTrue[Flatten[T], # === 0 &], Return[IdentityMatrix[r], Module]];
  H = hnfModDet[F, Join[MapThread[Join, {T, IdentityMatrix[r]}],
    MapThread[Join, {q IdentityMatrix[c], ConstantArray[0, {c, r}]}]], z, kc[F, q^c]];
  H[[c + 1 ;;, c + 1 ;;]]];

paramRound2LatticeStep::usage = "paramRound2LatticeStep[F, M, d, h, S, q, z] is one Round 2 step at the squarefree q of F[z] on the order with basis rows M over d, by kernel lattices over F[z] (see above): {M', d'} for the idealiser of the q-radical, or None when the order is maximal at every prime of q.";
paramRound2LatticeStep[F_Association, M_List, d_, h_List, S_List, q_, z_Symbol] := Module[
  {n = Length[M], T, H, tab, U, Mn, dn, cont},
  T = Map[rc[F, #/d^2] &, M . S . Transpose[M], {2}];
  If[!AllTrue[Flatten[T], PolynomialQ[#, z] &], throwInternal["paramIntegralBasisTraceNotIntegral"]];
  H = paramKernelLattice[F, T, q, z];
  If[H === kc[F, q] IdentityMatrix[n], Return[None, Module]];
  tab = Table[paramUpperSolve[F, M, paramReduceY[F, paramPolyTimes[M[[i]], M[[l]]], h, z]]/d, {i, n}, {l, n}];
  tab = Map[rc[F, #] &, tab, {3}];
  If[!AllTrue[Flatten[tab], PolynomialQ[#, z] &], throwInternal["paramIntegralBasisNotAnOrder"]];
  (* (qJ : J): the conditions of one basis element of J at a time, on the
     lattice U left by the earlier ones *)
  U = IdentityMatrix[n];
  Do[
    With[{Bk = Table[paramUpperSolve[F, H, Sum[H[[k, l]] tab[[i, l]], {l, n}]], {i, n}]},
      With[{ker = paramKernelLattice[F, U . Bk, q, z]},
        If[ker =!= IdentityMatrix[n], U = hnfModDet[F, Map[kc[F, #] &, ker . U, {2}], z, kc[F, q^n]]]]],
    {k, n}];
  If[U === kc[F, q] IdentityMatrix[n], Return[None, Module]];
  Mn = Map[kc[F, #] &, U . M, {2}];
  dn = kc[F, q d];
  Mn = hnf[F, Mn, z];
  cont = Fold[kGCD[F, #1, #2, z] &, dn, Select[Flatten[Mn], # =!= 0 &]];
  If[kDeg[F, cont, z] > 0,
    Mn = Map[kExactQuo[F, #, cont, z] &, Mn, {2}];
    dn = kExactQuo[F, dn, cont, z]];
  {hnf[F, Mn, z], kMonic[F, dn, z]}];

paramTraceRadical::usage = "paramTraceRadical[F, M, d, S, q, z, K, t] is the q-radical q O + (the lifts of the kernel of the trace form mod q) of the order O with basis rows M over d, S the power sums of the curve and K = F[t]/(q(t)): the matrix of its basis in the basis of O (Hermite form), or None when the trace form is nonsingular mod q (the radical is q O).";
paramTraceRadical[F_Association, M_List, d_, S_List, q_, z_Symbol, K_Association, t_Symbol] := Module[{n = Length[M], T, ker},
  (* the trace matrix of O, T = M S M^T / d^2, polynomial over F[z] *)
  T = Map[rc[F, #/d^2] &, M . S . Transpose[M], {2}];
  If[!AllTrue[Flatten[T], PolynomialQ[#, z] &], throwInternal["paramIntegralBasisTraceNotIntegral"]];
  ker = kNullSpaceRight[K, Map[kc[K, # /. z -> t] &, T, {2}]];
  If[ker === {}, Return[None, Module]];
  hnfModDet[F, Join[Map[kc[F, # /. t -> z] &, ker, {2}], q IdentityMatrix[n]], z, kc[F, q^n]]];

(* Trager`TraceRadical and Trager`Idealizer: the two halves of the step, on a  *)
(* curve g(x, y) = 0 and an order given by its basis (elements of k(x)[y]).    *)
round2Setting::usage = "round2Setting[g, x, y, q, basis] is {F, M, d, h, S, q} for Trager`TraceRadical and Trager`Idealizer: the base field, the order spanned by basis over k[x] as rows M (Hermite form) over d, the coefficients h of the monic g, its power sums S, q monic; or $Failed for arguments outside them.";
round2Setting[g0_, x_Symbol, y_Symbol, q0_, basis_List] := Module[{F = baseField[], g, n, h, s, rows, d, M, q},
  If[!PolynomialQ[g0, {x, y}] || !PolynomialQ[q0, x] || Exponent[q0, x] < 1 || Exponent[g0, y] < 1 ||
     !FreeQ[Coefficient[g0, y, Exponent[g0, y]], x], Return[$Failed, Module]];
  n = Exponent[g0, y];
  g = Expand[Together[g0/Coefficient[g0, y, n]]];
  h = Table[kc[F, Coefficient[g, y, j]], {j, 0, n - 1}];
  q = kMonic[F, kc[F, q0], x];
  If[Length[basis] =!= n || !AllTrue[basis, PolynomialQ[Together[#], y] || FreeQ[Denominator[Together[#]], y] &], Return[$Failed, Module]];
  rows = paramReduceY[F, CoefficientList[#, y], h, x] & /@ (Collect[Numerator[Together[#]], y]/Denominator[Together[#]] & /@ basis);
  d = kMonic[F, kc[F, PolynomialLCM @@ Append[Denominator[Together[#]] & /@ Flatten[rows], 1]], x];
  M = hnf[F, Map[kc[F, Together[d #]] &, rows, {2}], x];
  If[Length[M] =!= n || MemberQ[Diagonal[M], 0], Return[$Failed, Module]];
  s = ConstantArray[0, 2 n - 1]; s[[1]] = n;
  Do[s[[m + 1]] = kc[F, -(If[m <= n, m h[[n - m + 1]], 0] + Sum[h[[n - i + 1]] s[[m - i + 1]], {i, 1, Min[m - 1, n]}])],
    {m, 1, 2 n - 2}];
  {F, M, d, h, Table[s[[k + l - 1]], {k, n}, {l, n}], q}];
round2Elements::usage = "round2Elements[M, d, y] is the list of the elements of k(x)[y] with coordinate rows M on 1, y, ..., over the denominator d.";
round2Elements[M_List, d_, y_Symbol] := Together[#/d] & /@ (M . y^Range[0, Length[M] - 1]);
round2Run::usage = "round2Run[part, g, x, y, q, basis] is Trager`TraceRadical (part \"Radical\") or Trager`Idealizer (\"Idealizer\"), the symbols of g and q other than x and y taken as parameters.";
round2Run[part_String, g_, x_Symbol, y_Symbol, q_, basis_List] := Block[{tragerParams = Complement[Variables[{g, q, Together[basis]}], {x, y}]},
  Catch[Module[{st = round2Setting[g, x, y, q, basis], F, M, d, h, S, qm, t = Unique["tq"], K, H},
    If[st === $Failed, Return[$Failed, Module]];
    {F, M, d, h, S, qm} = st;
    If[part === "Radical",
      K = extField[t, qm /. x -> t];
      H = paramTraceRadical[F, M, d, S, qm, x, K, t];
      If[H === None, H = qm IdentityMatrix[Length[M]]];
      round2Elements[Map[kc[F, #] &, H . M, {2}], d, y],
      H = paramRound2Step[F, M, d, h, S, qm, y, x];
      If[H === None, round2Elements[M, d, y], round2Elements[H[[1]], H[[2]], y]]]], "TragerFail"]];

paramRound2Step::usage = "paramRound2Step[F, M, d, h, S, q, y, z] is one Round 2 step at the prime q of F[z] on the order with basis rows M over the denominator d (see ParamBasis.m): {M', d'} for the idealiser of the q-radical, or None when the order is q-maximal (the idealiser is the order itself).";
paramRound2Step[F_Association, M_List, d_, h_List, S_List, q_, y_Symbol, z_Symbol] := Module[
  {n = Length[M], t = Unique["tq"], K, phi, lift, H, tab, Bm, lker, U, Mn, dn, cont},
  K = Block[{tragerParams = Lookup[F, "vars", {}]}, extField[t, q /. z -> t]];
  phi[e_] := kc[K, e /. z -> t];
  lift[e_] := (e /. t -> z);
  (* 1. the q-radical *)
  H = paramTraceRadical[F, M, d, S, q, z, K, t];
  If[H === None, Return[None, Module]];
  (* products b_i b_l in b-coordinates: (M_i * M_l mod g) . M^-1 / d *)
  tab = Table[
    paramUpperSolve[F, M, paramReduceY[F, paramPolyTimes[M[[i]], M[[l]]], h, z] ] / d,
    {i, n}, {l, n}];
  tab = Map[rc[F, #] &, tab, {3}];
  If[!AllTrue[Flatten[tab], PolynomialQ[#, z] &], throwInternal["paramIntegralBasisNotAnOrder"]];
  (* 2. (qJ : J): rows i, columns (k, m) -- the m-th J-coordinate of b_i j_k *)
  Bm = Table[
    Flatten[Table[
      Map[phi, paramUpperSolve[F, H, Sum[H[[k, l]] tab[[i, l]], {l, n}]]],
      {k, n}]],
    {i, n}];
  lker = kNullSpaceRight[K, Transpose[Bm]];
  If[lker === {}, Return[None, Module]];
  U = hnfModDet[F, Join[Map[kc[F, lift[#]] &, lker, {2}], q IdentityMatrix[n]], z, kc[F, q^n]];
  If[U === kc[F, q] IdentityMatrix[n], Return[None, Module]];
  (* 3. the new order (1/q) U . b: rows U.M over q d, content removed *)
  Mn = Map[kc[F, #] &, U . M, {2}];
  dn = kc[F, q d];                  (* q and d monic *)
  Mn = hnf[F, Mn, z];
  cont = Fold[kGCD[F, #1, #2, z] &, dn, Select[Flatten[Mn], # =!= 0 &]];
  If[kDeg[F, cont, z] > 0,
    Mn = Map[kExactQuo[F, #, cont, z] &, Mn, {2}];
    dn = kExactQuo[F, dn, cont, z]];
  Mn = hnf[F, Mn, z];
  {Mn, kMonic[F, dn, z]}];
