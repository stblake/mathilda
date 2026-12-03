(* ::Package:: *)

(* ========================================================================== *)
(* Mumford.m -- divisors on y^2 = f(x), deg f = 2g + 1, in Mumford's          *)
(*              representation [a, b], [Be] Sec 1.1, [C] Sec 2-3.             *)
(*                                                                            *)
(* A semi-reduced divisor D = Sum n_i P_i - (Sum n_i) P_inf (no P_i together  *)
(* with its conjugate P_i' = (x_i, -y_i); a ramification point at most once)  *)
(* is the pair [a, b]: a = Prod (x - x_i)^n_i monic, deg b < deg a, and        *)
(* a | b^2 - f ([Be] Def 1.3, Prop 1.2).  D is reduced when deg a <= g, and    *)
(* every class of the Jacobian has exactly one reduced representative        *)
(* ([Be] Thm 1.1); D is principal iff its reduced representative is [1, 0]    *)
(* ([Be] Prop 1.5).                                                           *)
(*                                                                            *)
(* Over GF(p) (orders of the reduced divisors, Torsion.m) the group law is   *)
(* Cantor's: composition ([Be] Prop 1.4, [C] Alg 1)                           *)
(*   d = gcd(a1, a2, b1 + b2) = s1 a1 + s2 a2 + s3 (b1 + b2),                 *)
(*   a = a1 a2 / d^2,  b = (s1 a1 b2 + s2 a2 b1 + s3 (b1 b2 + f))/d mod a,    *)
(* then reduction ([Be] Lemma 1.1, [C] Alg 2): while deg a > g,                *)
(*   a <- (f - b^2)/a made monic,  b <- -b mod a.                             *)
(*                                                                            *)
(* Over the residue field K (characteristic 0) no reduction is ever needed:   *)
(* the divisors are built from disjoint pieces by Hensel lifting (a multiple  *)
(* n [a, b] of an effective divisor is [a^n, b_n], b_n the square root of f   *)
(* modulo a^n that lifts b) and the Chinese remainder theorem.               *)
(* ========================================================================== *)

(* -------------------------------------------------------------------------- *)
(* Cantor's arithmetic over GF(p).  A divisor is the list {a, b} of canonical *)
(* polynomials over GF(p) (btPC); the identity is {1, 0}.                     *)
(* -------------------------------------------------------------------------- *)

btCantorCompose::usage = "btCantorCompose[D1, D2, f, x, p] is the composition of the semi-reduced divisors D1 = {a1, b1} and D2 = {a2, b2} on y^2 = f over GF(p) ([Be] Prop 1.4, [C] Algorithm 1): the semi-reduced representative {a, b} of D1 + D2, not reduced.";
btCantorCompose[{a1_, b1_}, {a2_, b2_}, f_, x_Symbol, p_Integer] := Module[
  {d1, e1, e2, d, c1, c2, s1, s2, s3, a, b},
  {d1, e1, e2} = btPXGCD[a1, a2, x, p];
  If[d1 === 1,
    (* coprime supports: d = 1, s3 = 0 -- the CRT of the two square roots *)
    a = btPC[a1 a2, p];
    b = btPRem[e1 a1 b2 + e2 a2 b1, a, x, p];
    Return[{a, b}, Module]];
  {d, c1, c2} = btPXGCD[d1, b1 + b2, x, p];
  s1 = c1 e1; s2 = c1 e2; s3 = c2;
  a = btPQuo[a1 a2, btPC[d^2, p], x, p];
  b = btPRem[btPQuo[s1 a1 b2 + s2 a2 b1 + s3 (b1 b2 + f), d, x, p], a, x, p];
  {a, b}];

btCantorReduce::usage = "btCantorReduce[D, f, g, x, p] is the reduced representative of the semi-reduced divisor D = {a, b} on y^2 = f (genus g) over GF(p) ([Be] Lemma 1.1, [C] Algorithm 2): while deg a > g, a <- (f - b^2)/a (monic), b <- -b mod a.";
btCantorReduce[{a0_, b0_}, f_, g_Integer, x_Symbol, p_Integer] := Module[{a = a0, b = b0},
  While[btDeg[a, x] > g,
    a = btPMonic[btPQuo[f - b^2, a, x, p], x, p];
    b = btPRem[-b, a, x, p]];
  {a, If[a === 1, 0, b]}];

btCantorAdd::usage = "btCantorAdd[D1, D2, f, g, x, p] is the reduced representative of D1 + D2 over GF(p).";
btCantorAdd[D1_, D2_, f_, g_Integer, x_Symbol, p_Integer] :=
  btCantorReduce[btCantorCompose[D1, D2, f, x, p], f, g, x, p];

btCantorNeg::usage = "btCantorNeg[D, x, p] is -D = {a, -b mod a} for a reduced divisor D = {a, b} over GF(p) ([Be] Prop 1.3).";
btCantorNeg[{a_, b_}, x_Symbol, p_Integer] := {a, If[a === 1, 0, btPRem[-b, a, x, p]]};

btCantorMultiple::usage = "btCantorMultiple[D, n, f, g, x, p] is the reduced representative of n D over GF(p) (n an integer; double-and-add).";
btCantorMultiple[D_, n_Integer, f_, g_Integer, x_Symbol, p_Integer] := Module[
  {acc = {1, 0}, base = D, k = Abs[n]},
  If[n < 0, base = btCantorNeg[D, x, p]];
  While[k > 0,
    If[OddQ[k], acc = btCantorAdd[acc, base, f, g, x, p]];
    k = Quotient[k, 2];
    If[k > 0, base = btCantorAdd[base, base, f, g, x, p]]];
  acc];

btCantorZeroQ::usage = "btCantorZeroQ[D] is True when the reduced divisor D is the identity {1, 0} (a principal divisor, [Be] Prop 1.5).";
btCantorZeroQ[D_] := D === {1, 0};

(* -------------------------------------------------------------------------- *)
(* Characteristic 0: effective semi-reduced divisors over a field F of        *)
(* Trager's field layer (fieldQ[] or fieldNF[t, mu, theta]).                   *)
(* -------------------------------------------------------------------------- *)

btModInverse::usage = "btModInverse[F, c, m, x] is the inverse of the polynomial c modulo the polynomial m over F; an internal error when c is not a unit modulo m.";
btModInverse[F_Association, c_, m_, x_Symbol] := Module[{eg = kExtGCD[F, c, m, x]},
  If[eg[[1]] =!= 1, throwInternal["ModInverseNotUnit", <|"c" -> c, "m" -> m|>]];
  kRem[F, eg[[2]], m, x]];

btHensel::usage = "btHensel[F, a, b, n, f, x] is the square root b_n of f modulo a^n over F that lifts b (b^2 = f mod a, b a unit mod a): b_n^2 = f mod a^n, b_n = b mod a, deg b_n < n deg a. Newton's iteration, doubling the precision.";
btHensel[F_Association, a_, b_, n_Integer, f_, x_Symbol] := Module[{k = 1, k2, M, bb = kc[F, b]},
  While[k < n,
    k2 = Min[2 k, n];
    M = kc[F, a^k2];
    bb = kRem[F, bb - kRem[F, kc[F, (bb^2 - f)], M, x] btModInverse[F, kc[F, 2 bb], M, x], M, x];
    k = k2];
  If[n === 1, bb = kRem[F, bb, kc[F, a], x]];
  bb];

btCRT::usage = "btCRT[F, D1, D2, x] is the divisor D1 + D2 = {a1 a2, b} of two effective semi-reduced divisors D1 = {a1, b1}, D2 = {a2, b2} over F with coprime supports (gcd(a1, a2) = 1): b = b1 mod a1, b = b2 mod a2.";
btCRT[F_Association, {a1_, b1_}, {a2_, b2_}, x_Symbol] := Module[{inv, a},
  If[a1 === 1, Return[{a2, b2}, Module]];
  If[a2 === 1, Return[{a1, b1}, Module]];
  inv = btModInverse[F, kRem[F, a1, a2, x], a2, x];
  a = kc[F, a1 a2];
  {a, kRem[F, b1 + a1 kRem[F, (b2 - b1) inv, a2, x], a, x]}];

btDivisorQ::usage = "btDivisorQ[F, D, f, x] is True when D = {a, b} is a Mumford pair over F: a monic, deg b < deg a, a | b^2 - f.";
btDivisorQ[F_Association, {a_, b_}, f_, x_Symbol] :=
  kc[F, kLC[F, a, x]] === 1 && btDeg[kc[F, b], x] < btDeg[kc[F, a], x] &&
    kRem[F, kc[F, b^2 - f], kc[F, a], x] === 0;
