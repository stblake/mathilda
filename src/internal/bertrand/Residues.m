(* ::Package:: *)

(* ========================================================================== *)
(* Residues.m -- the residues of the remainder P/(Q w) dx, their Q-basis, and *)
(*               the divisors of the basis elements ([Be] Sec 2.2 steps 1-2). *)
(*                                                                            *)
(* Q is squarefree and coprime to f, so over each root x0 of Q lie two places  *)
(* (x0, +-w0), w0^2 = f(x0), where the residue is +-P(x0)/(Q'(x0) w0).  All    *)
(* residues are the roots of                                                  *)
(*     R(z) = S(z^2),   S(W) = Res_x(W Q'^2 f - P^2, Q)                        *)
(* ([Be] step 1: Res_x(Res_y(z y Q' - P, y^2 - f), Q)).  R is even: residues   *)
(* come in pairs r, -r, and the places of residue -r are the conjugates of the *)
(* places of residue r.  The places of residue r form the effective divisor    *)
(*     H(r) = [a_r, b_r],  a_r = gcd(Q, P^2 - r^2 Q'^2 f),                     *)
(*                         b_r = P / (r Q') mod a_r                           *)
(* ([Be] DivToResidue: at such a place w = P/(r Q')), and H(-r) = [a_r, -b_r]  *)
(* is its conjugate sigma(H(r)).                                              *)
(*                                                                            *)
(* With a Q-basis beta_1..beta_k of the residues and integer coordinates       *)
(* r = Sum_i M(r)_i beta_i (Trager's qBasis), the divisor of beta_i is         *)
(*     D_i = Sum_r M(r)_i H(r) = E_i - sigma(E_i),                             *)
(*     E_i = Sum_{r in reps} |M(r)_i| H(sign(M(r)_i) r),                       *)
(* r over one residue of each pair +-r.  E_i is effective and semi-reduced    *)
(* (no place with its conjugate: those have opposite residues), and its pieces *)
(* have pairwise coprime a's, so E_i = [Prod a^|M|, CRT of Hensel lifts].     *)
(* D_i ~ 2 E_i in the Jacobian, so D_i is torsion iff E_i is.                  *)
(* ========================================================================== *)

btResiduePolynomial::usage = "btResiduePolynomial[P, Q, f, x, Z] is the monic squarefree polynomial over Q whose roots are the residues of P/(Q w) dx on w^2 = f (Q squarefree, coprime to f and to P): the squarefree part of S(Z^2), S(W) = Res_x(W Q'^2 f - P^2, Q). It is 1 when Q is constant.";
btResiduePolynomial[P_, Q_, f_, x_Symbol, Z_Symbol] := Module[{W = Unique["W"], S, R, sf},
  If[btDeg[Q, x] <= 0, Return[1, Module]];
  S = Expand[Resultant[Expand[W D[Q, x]^2 f - P^2], Q, x]];
  If[S === 0 || Coefficient[S, W, 0] === 0, throwInternal["ResidueResultantDegenerate", <|"P" -> P, "Q" -> Q|>]];
  R = Expand[S /. W -> Z^2];
  sf = Times @@ (First /@ Select[FactorList[R], !FreeQ[#[[1]], Z] &]);
  Expand[sf/Coefficient[sf, Z, Exponent[sf, Z]]]];

btResidueDivisor::usage = "btResidueDivisor[F, P, Q, f, r, x] is the divisor H(r) = {a, b} of the places of residue r of P/(Q w) dx over the field F containing r ([Be] DivToResidue): a = gcd(Q, P^2 - r^2 Q'^2 f), b = P/(r Q') mod a.";
btResidueDivisor[F_Association, P_, Q_, f_, r_, x_Symbol] := Module[{Qp = D[Q, x], a, b},
  a = kGCD[F, kc[F, Q], kc[F, P^2 - r^2 Qp^2 f], x];
  If[btDeg[a, x] <= 0, throwInternal["ResidueDivisorEmpty", <|"r" -> r|>]];
  b = kRem[F, kc[F, P btModInverse[F, kRem[F, kc[F, r Qp], a, x], a, x]], a, x];
  {a, b}];

btPairs::usage = "btPairs[F, roots] pairs each root r of an even residue polynomial with the index of -r: the list of {i, j} with roots[[j]] = -roots[[i]], i < j, one per pair. An unpaired root is an internal error.";
btPairs[F_Association, roots_List] := Module[{n = Length[roots], used = {}, out = {}, j},
  Do[
    If[!MemberQ[used, i],
      j = SelectFirst[Range[i + 1, n], !MemberQ[used, #] && kc[F, roots[[i]] + roots[[#]]] === 0 &, None];
      If[j === None, throwInternal["ResidueUnpaired", <|"r" -> roots[[i]]|>]];
      used = Join[used, {i, j}];
      AppendTo[out, {i, j}]],
    {i, n}];
  out];

btResidueFieldOver::usage = "btResidueFieldOver[F0, R, Z, t] is the residue field L of the squarefree polynomial R(Z) over the base field F0 = Q(theta) = fieldNF[s, mu, theta] (an even-degree curve moved to an odd model over Q(theta)), with theta in it. The residues of a differential do not depend on the coordinate, nor on the exact part Hermite reduction removes, and the integrand is over Q: R is in Q[Z] (its coefficients reduce to rationals). When every residue is rational (R splits over Q), L = Q(theta) at once; otherwise L is the tower over Q(theta) (btResidueFieldTower: adjoining theta to the residue field over Q instead gave far larger minimal polynomials and was slower). It returns <|\"F\" -> L, \"roots\" -> {alpha_i in L}, \"base\" -> s -> theta as an element of L|>; every root is checked exactly. The embedding of L is any root of its minimal polynomial: the computation is algebraic in L (the pull-back uses theta's representation in L), so each embedding gives an antiderivative of the rational integrand.";
btResidueFieldOver[F0_Association, R_, Z_Symbol, t_Symbol] := Module[{s = F0["t"], fl},
  (* every residue rational: L = Q(theta) itself *)
  If[FreeQ[R, s],
    fl = Select[FactorList[R], !FreeQ[#[[1]], Z] &];
    If[AllTrue[fl, Exponent[#[[1]], Z] === 1 &],
      Return[<|"F" -> fieldNF[t, F0["mu"] /. s -> t, F0["theta"]],
               "roots" -> (-Coefficient[#[[1]], Z, 0]/Coefficient[#[[1]], Z, 1] & /@ fl),
               "base" -> (s -> t)|>, Module]]];
  btResidueFieldTower[F0, R, Z, t]];

btResidueFieldTower::usage = "btResidueFieldTower[F0, R, Z, t] is btResidueFieldOver for an R whose coefficients involve theta: K = Q(theta); while R has an irreducible factor h of degree > 1 over K (factorOverField), K becomes K(beta) (extendFieldByRoot), theta carried along. Same return value.";
btResidueFieldTower[F0_Association, R_, Z_Symbol, t_Symbol] := Module[
  {s = F0["t"], K, th, RK, facs, h, K2, roots},
  K = fieldNF[t, F0["mu"] /. s -> t, F0["theta"]];
  th = t;
  While[True,
    RK = kc[K, R /. s -> th];
    facs = factorOverField[K, RK, Z];
    h = SelectFirst[facs, Exponent[#, Z] > 1 &, None];
    If[h === None, Break[]];
    K2 = extendFieldByRoot[K, h, Z];
    th = kc[K2, th /. t -> K2["embed"]];
    K = fieldNF[t, K2["mu"], First[rootObjects[K2["mu"], t]]]];
  roots = kc[K, -Coefficient[#, Z, 0]] & /@ facs;
  If[Length[roots] =!= Exponent[R, Z] || !AllTrue[roots, kc[K, RK /. Z -> #] === 0 &],
    throwInternal["ResidueFieldOverRoots", <|"R" -> R|>]];
  <|"F" -> K, "roots" -> roots, "base" -> (s -> th)|>];

btResidues::usage = "btResidues[F0, P, Q, f, x] gathers the residue data of P/(Q w) dx over the base field F0 (Q, or Q(theta) = fieldNF[s, mu, theta]): <|\"F\" -> residue field L, \"basis\" -> {beta_i}, \"E\" -> {E_i}, \"P\", \"Q\", \"f\" -> the data over L, \"R\" -> the residue polynomial R(Z) (over F0), \"roots\" -> the residues in L|> with D_i = E_i - sigma(E_i) the divisor of beta_i. \"basis\" is {} when there are no residues.";
btResidues[F0_Association, P0_, Q0_, f0_, x_Symbol] := Module[
  {Z = Unique["Z"], t = Unique["t"], R, rf, F, roots, pairs, qb, H, es, P = P0, Q = Q0, f = f0, sub = None},
  If[F0["Type"] === "Q",
    R = btResiduePolynomial[P, Q, f, x, Z];
    If[R === 1, Return[<|"F" -> F0, "basis" -> {}, "E" -> {}, "P" -> P, "Q" -> Q, "f" -> f, "R" -> 1, "roots" -> {}|>, Module]];
    rf = residueField[R, Z, t],
    (* over Q(theta): R(Z) over F0, made squarefree over F0, then the absolute field *)
    R = btResiduePolynomialOver[F0, P, Q, f, x, Z];
    If[R === 1, Return[<|"F" -> F0, "basis" -> {}, "E" -> {}, "P" -> P, "Q" -> Q, "f" -> f, "R" -> 1, "roots" -> {}|>, Module]];
    rf = btResidueFieldOver[F0, R, Z, t];
    sub = rf["base"];
    {P, Q, f} = kc[rf["F"], # /. sub] & /@ {P, Q, f}];
  F = rf["F"]; roots = rf["roots"];
  pairs = btPairs[F, roots];
  qb = qBasis[F, roots];
  btVerbose[1, "residues (Residues.m): R(Z), the residue field, the Q-basis of the residues", "R(Z)" -> R,
    "residue field" -> If[F["Type"] === "Q", "Q", F["mu"]], "residues" -> roots, "Q-basis" -> qb["basis"]];
  H = btResidueDivisor[F, P, Q, f, roots[[#[[1]]]], x] & /@ pairs;
  es = Table[btBasisDivisor[F, H, qb["coeffs"][[pairs[[All, 1]], i]], f, x], {i, Length[qb["basis"]]}];
  btVerbose[1, "basis divisors E_i in Mumford representation {A, B} (A | B^2 - f)", "E" -> es];
  btVerbose[2, "residue divisors of the conjugate pairs (Mumford)", "H" -> H];
  <|"F" -> F, "basis" -> qb["basis"], "E" -> es, "P" -> P, "Q" -> Q, "f" -> f, "base" -> sub, "R" -> R, "roots" -> roots|>];

btResiduePolynomialOver::usage = "btResiduePolynomialOver[F0, P, Q, f, x, Z] is btResiduePolynomial over the number field F0 (Q monic, squarefree, coprime to f and P): the monic squarefree part over F0 of S(Z^2), S the characteristic polynomial of multiplication by r = P^2/(Q'^2 f) mod Q in F0[x]/(Q) (so the roots of S are the values r(x_i) at the roots x_i of Q). It is computed from the traces Tr(r^k), k = 1..deg Q, by Newton's identities -- O(deg Q^2) operations in F0, where a resultant over Q[s] reduced modulo mu afterwards swelled to thousands of digits (19 s on a sextic theta). 1 when Q is constant.";
btResiduePolynomialOver[F0_Association, P_, Q0_, f_, x_Symbol, Z_Symbol] := Module[
  {Q = kMonic[F0, Q0, x], d, c, p, r, rk, s, e, S, R, g, W = Unique["W"]},
  d = btDeg[Q, x];
  If[d <= 0, Return[1, Module]];
  c = Table[kc[F0, Coefficient[Q, x, j]], {j, 0, d}];
  (* power sums p_j of the roots of Q, j = 0 .. d - 1 (Newton) *)
  p = Table[0, {d}]; p[[1]] = d;
  Do[p[[k + 1]] = kc[F0, -(k c[[d - k + 1]] + Sum[c[[d - i + 1]] p[[k - i + 1]], {i, 1, k - 1}])], {k, 1, d - 1}];
  r = kRem[F0, kc[F0, P^2 btModInverse[F0, kRem[F0, kc[F0, D[Q, x]^2 f], Q, x], Q, x]], Q, x];
  (* traces s_k = Tr(r^k) *)
  rk = 1;
  s = Table[rk = kRem[F0, kc[F0, rk r], Q, x];
    kc[F0, Sum[Coefficient[rk, x, j] p[[j + 1]], {j, 0, d - 1}]], {k, d}];
  (* elementary symmetric functions e_k, k e_k = Sum (-1)^(i-1) e_(k-i) s_i *)
  e = Table[0, {d + 1}]; e[[1]] = 1;
  Do[e[[k + 1]] = kc[F0, Sum[(-1)^(i - 1) e[[k - i + 1]] s[[i]], {i, 1, k}]/k], {k, 1, d}];
  S = kc[F0, Sum[(-1)^k e[[k + 1]] W^(d - k), {k, 0, d}]];
  R = kc[F0, S /. W -> Z^2];
  g = kGCD[F0, R, kc[F0, D[R, Z]], Z];
  kMonic[F0, kExactQuo[F0, R, g, Z], Z]];

btBasisDivisor::usage = "btBasisDivisor[F, H, m, f, x] is E = Sum_j |m_j| H_j^(sign m_j) as a Mumford pair {A, B} over F: H_j = {a_j, b_j} the divisor of the representative residue r_j, the conjugate {a_j, -b_j} for m_j < 0, each lifted to a_j^|m_j| (btHensel) and the pieces joined by btCRT (their supports are disjoint).";
btBasisDivisor[F_Association, H_List, m_List, f_, x_Symbol] := Module[{acc = {1, 0}, piece},
  (* the pieces a_j^|m_j| are built in characteristic 0: a coordinate past
     btOption["MaxMultiple"] is a polynomial of absurd degree (one of 7 10^13
     aborted GMP, B09) -- no verdict, the integrand goes to Trager *)
  If[Max[Abs[m]] > btOption["MaxMultiple"],
    throwDecline["a residue divisor coordinate is too large to build", <|"m" -> Max[Abs[m]]|>]];
  Do[
    If[m[[j]] =!= 0,
      piece = {kc[F, H[[j, 1]]^Abs[m[[j]]]],
               btHensel[F, H[[j, 1]], Sign[m[[j]]] H[[j, 2]], Abs[m[[j]]], f, x]};
      acc = btCRT[F, acc, piece, x]],
    {j, Length[H]}];
  acc];
