(* ::Package:: *)

(* ========================================================================== *)
(* PrincipalGen.m -- the principality test of [T] Ch 6 Sec 1 pp.64-65.        *)
(*                                                                            *)
(* Let delta be a divisor of degree 0 with no place at infinity, and I its    *)
(* ideal.  An element u of I has ord_P u >= delta_P at every finite place; if *)
(* moreover u has no pole at infinity then div(u) >= delta, and both having   *)
(* degree 0 forces div(u) = delta.  So delta is principal iff I contains a    *)
(* nonzero element regular at infinity, and that element is the generator     *)
(* (unique up to a constant).  With a basis of I normal at infinity such an   *)
(* element exists iff some basis row is itself regular at infinity (order     *)
(* k_i >= 0), because the order of Sum p_i row_i is the least order of its    *)
(* terms.  The test is exact: no heuristic verification is needed.            *)
(* ========================================================================== *)

principalGenerator::usage = "principalGenerator[F, B, I] decides whether the degree-0 divisor whose ideal is I (support at finite places only) is principal. It returns the generator u (coordinate list, div(u) equal to the divisor) or None.";
principalGenerator[F_Association, B_Association, I_Association] := Module[{x = B["x"], nrm, pos, pr},
  pr = principalRowModular[F, B, I];
  If[pr === None, Return[None, Module]];
  If[MatchQ[pr, {_Integer, _List}], Return[rc[F, #/I["den"]] & /@ pr[[2]], Module]];
  nrm = normalizeAtInfinity[F, B, I["M"], I["den"], x];
  pos = SelectFirst[Range[Length[nrm["rows"]]], nrm["k"][[#]] >= 0 &, None];
  If[pos === None, None,
    rc[F, #/I["den"]] & /@ nrm["rows"][[pos]]]];

(* The modular shortcut (FLINT`PolynomialPrincipalRow, src/poly/ffield/      *)
(* ff_wpopov.c).  The elements of I regular at infinity are the v = c M (M   *)
(* the Hermite form, c polynomial) with deg v_j + delta_j <= deg den.        *)
(*  - Absence.  Reduce modulo a prime P of K at which M and den are integral *)
(*    and keep the degrees of den and of the diagonal of M.  Such a v, made  *)
(*    primitive at P, reduces to a nonzero element of the reduced module     *)
(*    with the same bound (Gauss's lemma on c det M = v adj M).  The keys of *)
(*    a weak Popov form over the residue field decide that bound in word     *)
(*    arithmetic: when every key exceeds deg den, the divisor is not         *)
(*    principal.                                                             *)
(*  - Presence.  The row of the weak Popov form that is regular at infinity  *)
(*    is reconstructed ALONE from images modulo primes (the same steps as    *)
(*    the full form, so the same row), and certified: it lies in I and has   *)
(*    no pole at infinity, so it generates the divisor.                      *)
(* On nested_17-iv the full form over a degree-6 field took 7-150 s per call  *)
(* (Hermite forms with 400-1300 digit coefficients) and 988 s for the         *)
(* order-3 multiple, whose other rows reach 24690 digits while its regular    *)
(* row has 19.  Without a conclusion the full form runs as before.           *)
principalRowModular::usage = "principalRowModular[F, B, I] is None when reduction modulo one prime of F proves that the degree-0 divisor of the ideal I (Hermite form I[\"M\"], denominator I[\"den\"]) is not principal, {i, v} when v, row i of the weak Popov form of I[\"M\"] (normalizeAtInfinity), is certified to generate it, and anything else without a conclusion. Over Q and number fields, with the native kernels and tragerOption[\"ModularPrincipalTest\"] (default True).";
principalRowModular[F_Association, B_Association, I_Association] := (
  If[!TrueQ[tragerOption["ModularPrincipalTest"]] || !nativeQ[F] || !MemberQ[{"Q", "NF"}, F["Type"]] ||
     !VectorQ[B["delta"], IntegerQ], Return[$Failed]];
  FLINT`PolynomialPrincipalRow[I["M"], B["x"], B["delta"], I["den"], Sequence @@ nativeOpts[F]]);

principalQ::usage = "principalQ[F, B, I] is True when the degree-0 divisor with ideal I is principal.";
principalQ[F_Association, B_Association, I_Association] := principalGenerator[F, B, I] =!= None;
