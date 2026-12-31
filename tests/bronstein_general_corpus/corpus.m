(* ::Package:: *)
(* ========================================================================== *)
(* tests/bronstein_general_corpus/corpus.m -- adversarial corpus for the      *)
(* integration of elementary functions with arbitrary algebraic functions at  *)
(* any level of a Log/Exp tower ([B90] M. Bronstein, Integration of Elementary *)
(* Functions, JSC 9 (1990) 117-173, journal pages).  Run by run.py.           *)
(*                                                                            *)
(* One Association per case:                                                  *)
(*   "id"      stable label                                                   *)
(*   "cat"     elementary | nonelementary | nearmiss | logpart | edge | paper *)
(*   "expect"  "elementary" | "nonelementary"                                 *)
(*   "f"       the integrand, held                                            *)
(*   "F"       a known antiderivative, held, or None (then "why" proves that  *)
(*             one exists)                                                    *)
(*   "why"     the argument for the verdict; "derivative" when f = D[F, x]    *)
(*   "tags"    strings; "pair:<name>" links a near miss to its neighbour      *)
(*   "source"  a citation, or "corpus"                                        *)
(* No verdict here comes from an integrator.  The constructors:               *)
(*   gcD[id, cat, tags, F, source]          f = D[F, x]                       *)
(*   gcE[id, cat, tags, f, F | None, why, source]      elementary             *)
(*   gcN[id, cat, tags, f, why, source]                non-elementary         *)
(*                                                                            *)
(* The arguments quoted by "why":                                             *)
(* [S] Substitution.  Let u(x) and its inverse be elementary (u = Log[x],     *)
(*     E^x, x^Sqrt[2], Sqrt[x], ...).  Int g(u) u' dx is elementary iff       *)
(*     Int g(t) dt is: compose an antiderivative with u or its inverse.       *)
(* [H] Holomorphic differentials.  A nonzero differential without poles on a  *)
(*     curve of genus >= 1 has no elementary integral: by Liouville it would  *)
(*     be dv + Sum c_i du_i/u_i; without residues the logarithms can be       *)
(*     dropped (a multiple of each divisor is zero), and dv without poles     *)
(*     forces v constant.                                                     *)
(* [T] Torsion.  A differential with residues Sum b_j D_j (b_j independent    *)
(*     over Q) is elementary only if every D_j is a torsion divisor class.    *)
(*     On Y^2 = g(t), P - (-P) ~ 2 P - 2 O.  A point with rational            *)
(*     coordinates that violates Nagell-Lutz has infinite order.              *)
(*     Consequence: if w is elementary, w + c dt/Y (c != 0) is not, by [H].   *)
(* [C] Chebyshev.  Int t^m (a + b t^n)^p dt (m, n, p rational) is elementary  *)
(*     iff p, (m+1)/n or (m+1)/n + p is an integer.                           *)
(* [R] Liouville for exponentials.  Int r E^g with r, g in a field k of       *)
(*     algebraic functions of t (g not constant) is elementary iff            *)
(*     v' + g' v = r has a solution v in k.  At a pole of v of order m, v'    *)
(*     has one of order m + 1.                                                *)
(* [L] Liouville for logarithms.  If Int (a Log[u] + b), a, b in k, Log[u]    *)
(*     not in k, is elementary, then a = v' + c u'/u with v in k, c constant. *)
(* [Li2] Int Log[1 + t]/t dt, Int Log[t]/(1 + t) dt are not elementary: by    *)
(*     [L], 1/(1 + t) = v' + c/t is impossible for v in C(t).                 *)
(* [sum] elementary + non-elementary is non-elementary.                       *)
(* ========================================================================== *)

SetAttributes[{gcD, gcE, gcN, gcU}, HoldAll];
(* gcU: zero on part of its domain, so Integrate must leave it undecided *)
gcU[id_, cat_, tags_, f_, why_, src_] := <|"id" -> id, "cat" -> cat, "expect" -> "undecided", "f" -> Hold[f], "F" -> None, "why" -> why, "tags" -> tags, "source" -> src|>;
gcD[id_, cat_, tags_, F_, src_] := <|"id" -> id, "cat" -> cat, "expect" -> "elementary", "f" -> Hold[D[F, x]], "F" -> Hold[F], "why" -> "derivative", "tags" -> tags, "source" -> src|>;
gcE[id_, cat_, tags_, f_, F_, why_, src_] := <|"id" -> id, "cat" -> cat, "expect" -> "elementary", "f" -> Hold[f], "F" -> If[Unevaluated[F] === None, None, Hold[F]], "why" -> why, "tags" -> tags, "source" -> src|>;
gcN[id_, cat_, tags_, f_, why_, src_] := <|"id" -> id, "cat" -> cat, "expect" -> "nonelementary", "f" -> Hold[f], "F" -> None, "why" -> why, "tags" -> tags, "source" -> src|>;

(* torsion on Y^2 = g(t), (0, Sqrt[g(0)]) of order N on the elliptic curve in
   Tate's normal form (Kubert's parametrisations): a + b Y has the divisor
   N P - N O, a^2 - b^2 g = const t^N; computed by linear algebra and checked
   by that identity.  gcTate[key] = {N, g, a, b} as polynomials in Slot[1]     *)
gcTate = <|
  "4" -> {4, 4 - 4 # - 7 #^2 + 4 #^3 &, 2 - # - 2 #^2 &, 1 &},
  "5" -> {5, 4 + 4 # - 7 #^2 + 4 #^3 &, 2 + 3 # - #^2 &, 1 + # &},
  "6" -> {6, 36 + 12 # - 23 #^2 + 4 #^3 &, 18 + 15 # - 4 #^2 - 2 #^3 &, 3 + 2 # &},
  "7" -> {7, 16 + 8 # - 15 #^2 + 4 #^3 &, 16 + 24 # + #^2 - 5 #^3 &, 4 + 5 # + #^2 &},
  "8" -> {8, 9 + 3 # - 47 #^2/4 + 4 #^3 &, 72 + 132 # + 14 #^2 - 49 #^3 - 8 #^4 &, 24 + 40 # + 14 #^2 &},
  "9" -> {9, 144 + 72 # - 39 #^2 + 4 #^3 &, 432 + 648 # + 243 #^2 - 9 #^3 - 9 #^4 &, 36 + 45 # + 15 #^2 + #^3 &},
  "10" -> {10, 576 + 240 # - 71 #^2 + 4 #^3 &, 4608 + 5952 # + 2264 #^2 + 159 #^3 - 36 #^4 - 2 #^5 &, 192 + 208 # + 67 #^2 + 6 #^3 &},
  "12" -> {12, 44100 - 18060 # + 1009 #^2 + 4 #^3 &, 3858750 - 4171125 # + 1717100 #^2 - 332795 #^3 + 29884 #^4 - 961 #^5 - 2 #^6 &, 18375 - 16100 # + 5055 #^2 - 668 #^3 + 31 #^4 &}|>;
(* Log[(a + b Y)/(a - b Y)] at t = u *)
gcTateLog[key_, u_] := With[{r = gcTate[key]}, Log[(r[[3]][u] + r[[4]][u] Sqrt[r[[2]][u]])/(r[[3]][u] - r[[4]][u] Sqrt[r[[2]][u]])]];
(* the order 5 and 7 families over Q(d) *)
gcG5[d_, u_] := d^2 - 2 d u + 2 d^2 u + u^2 - 6 d u^2 + d^2 u^2 + 4 u^3;
gcA5[d_, u_] := d + (2 d - 1) u + (d - 3) u^2;
gcG7[d_, u_] := u^2 + 4 u^3 + 2 u^2 d + 2 u d^2 + 3 u^2 d^2 - 6 u^2 d^3 + d^4 - 4 u d^4 + u^2 d^4 - 2 d^5 + 2 u d^5 + d^6;
gcA7[d_, u_] := -d^4 + d^5 + u^3 (-3 - 3 d + d^2) + u^2 (-1 - 3 d - 4 d^2 + 3 d^3) + u (-2 d^2 - 2 d^3 + 3 d^4);

bronsteinGeneralCorpus = {

(* ======================================================== paper examples == *)
gcE["B90-134", "paper", {"hermite", "log"}, (x + 1)/((x Log[x] + x^2) Sqrt[x + Log[x]]), -2/Sqrt[x + Log[x]], "checked by differentiation", "[B90] p. 134"],
gcN["B90-138", "paper", {"nested", "residue", "log"}, (Log[x] + Sqrt[Log[x] + Sqrt[Log[x]]])/(1 + Log[x]), "residue polynomial z^4 + 4x z^3 + 8x^2 z^2 + 8x^3 z + 5x^4 has non-constant roots (Prop. 2.9)", "[B90] p. 138"],
gcN["B90-139", "paper", {"residue", "log", "height2"}, Log[1 + E^x]^(1/3)/(1 + Log[1 + E^x]), "residue polynomial -z^3 - (1 + E^x)^3/E^(3x) (Prop. 2.9)", "[B90] p. 139"],
gcE["B90-147", "paper", {"logpart", "log"}, ((x^2 + 2 x + 1) Sqrt[x + Log[x]] + (3 x + 1) Log[x] + 3 x^2 + x)/((x Log[x] + x^2) Sqrt[x + Log[x]] + x^2 Log[x] + x^3), 2 Log[x + Sqrt[x + Log[x]]] + 2 Sqrt[x + Log[x]], "checked by differentiation; the displayed integral has x^2 + x + 1, a misprint: the normal form of f, the residues and the answer of p. 147 are those of x^2 + 2 x + 1", "[B90] p. 147"],
gcN["B90-147m", "paper", {"logpart", "log", "residue"}, ((x^2 + x + 1) Sqrt[x + Log[x]] + (3 x + 1) Log[x] + 3 x^2 + x)/((x Log[x] + x^2) Sqrt[x + Log[x]] + x^2 Log[x] + x^3), "the integrand as printed: B90-147 minus 1/(Y (x + Y)), Y = Sqrt[x + Log[x]], whose residue at Y = -x is 2/(2 x - 1 - 1/x) up to sign, not constant", "[B90] p. 147, misprint"],
gcE["B90-158", "paper", {"exp", "special-place"}, (3 (x + E^x)^(1/3) + (2 x^2 + 3 x) E^x + 5 x^2)/(x (x + E^x)^(1/3)), 3 x (x + E^x)^(2/3) + 3 Log[x], "checked by differentiation", "[B90] p. 158"],

(* ============================================ 1. elementary: derivatives == *)
(* nested radicals over a logarithm *)
gcD["E-nl-1", "elementary", {"nested", "log"}, Sqrt[1 + Sqrt[Log[x]]], "corpus"],
gcD["E-nl-2", "elementary", {"nested", "log"}, Sqrt[Log[x] + Sqrt[Log[x]]], "corpus"],
gcD["E-nl-3", "elementary", {"nested", "log", "base-alg"}, Sqrt[Log[x] + Sqrt[x]], "corpus"],
gcD["E-nl-4", "elementary", {"nested", "log"}, x Sqrt[x + Sqrt[Log[x]]], "corpus"],
gcD["E-nl-5", "elementary", {"nested", "log", "logpart"}, Log[1 + Sqrt[1 + Sqrt[Log[x]]]], "corpus"],
gcD["E-nl-6", "elementary", {"nested", "log", "logpart"}, Log[x + Sqrt[Log[x] + Sqrt[Log[x]]]], "corpus"],
gcD["E-nl-7", "elementary", {"nested", "log", "logpart", "base-alg"}, Log[Log[x] + Sqrt[Log[x] + Sqrt[x]]], "corpus"],
gcD["E-nl-8", "elementary", {"nested", "log", "degree8"}, Sqrt[1 + Sqrt[1 + Sqrt[Log[x]]]], "corpus"],
gcD["E-nl-9", "elementary", {"nested", "log", "degree6"}, (1 + Sqrt[Log[x]])^(1/3), "corpus"],
gcD["E-nl-10", "elementary", {"nested", "log", "degree6"}, Sqrt[x + (Log[x] + 1)^(1/3)], "corpus"],
gcD["E-nl-11", "elementary", {"nested", "log"}, Log[x] Sqrt[Log[x] + Sqrt[x + Log[x]]], "corpus"],
gcD["E-nl-12", "elementary", {"nested", "log", "pole"}, 1/(Log[x] - Sqrt[1 + Sqrt[Log[x]]]), "corpus"],
gcD["E-nl-13", "elementary", {"nested", "log", "pole"}, 1/(x + Sqrt[Log[x] + Sqrt[Log[x]]])^2, "corpus"],
(* nested radicals over an exponential *)
gcD["E-ne-1", "elementary", {"nested", "exp"}, Sqrt[1 + Sqrt[1 + E^x]], "corpus"],
gcD["E-ne-2", "elementary", {"nested", "exp"}, Sqrt[x + Sqrt[E^x + 1]], "corpus"],
gcD["E-ne-3", "elementary", {"nested", "exp"}, Sqrt[E^x + Sqrt[x + E^x]], "corpus"],
gcD["E-ne-4", "elementary", {"nested", "exp", "logpart"}, Log[E^x + Sqrt[1 + Sqrt[1 + E^x]]], "corpus"],
gcD["E-ne-5", "elementary", {"nested", "exp", "logpart"}, Log[x + Sqrt[x + Sqrt[E^x + 1]]], "corpus"],
gcD["E-ne-6", "elementary", {"nested", "exp"}, E^x Sqrt[1 + Sqrt[1 + E^x]], "corpus"],
gcD["E-ne-7", "elementary", {"nested", "exp", "special-place"}, Sqrt[1 + Sqrt[1 + E^x]]/E^x, "corpus"],
gcD["E-ne-8", "elementary", {"nested", "exp", "special-place", "ramified-special"}, Sqrt[E^x + E^(x/2) + x], "corpus"],
gcD["E-ne-9", "elementary", {"nested", "exp", "degree6"}, (E^x + Sqrt[1 + E^x])^(1/3), "corpus"],
gcD["E-ne-10", "elementary", {"nested", "exp", "special-place"}, x Sqrt[E^x + Sqrt[E^x + 1]]/E^(2 x), "corpus"],
(* composita *)
gcD["E-co-1", "elementary", {"compositum", "log"}, Sqrt[Log[x]] + Sqrt[1 + Log[x]], "corpus"],
gcD["E-co-2", "elementary", {"compositum", "log", "logpart"}, Log[Sqrt[Log[x]] + Sqrt[1 + Log[x]] + 1], "corpus"],
gcD["E-co-3", "elementary", {"compositum", "log", "logpart"}, Log[x + Sqrt[Log[x]] + Sqrt[x + Log[x]]], "corpus"],
gcD["E-co-4", "elementary", {"compositum", "log", "degree6"}, Sqrt[Log[x]] (x + Log[x])^(1/3), "corpus"],
gcD["E-co-5", "elementary", {"compositum", "log", "degree6", "logpart"}, Log[Sqrt[Log[x]] + (1 + Log[x])^(1/3)], "corpus"],
gcD["E-co-6", "elementary", {"compositum", "exp"}, Sqrt[x + E^x] + (1 + E^x)^(1/3), "corpus"],
gcD["E-co-7", "elementary", {"compositum", "exp"}, Sqrt[1 + E^x] Sqrt[x + E^x], "corpus"],
gcD["E-co-8", "elementary", {"compositum", "exp", "logpart"}, Log[Sqrt[1 + E^x] + Sqrt[x + E^x]], "corpus"],
gcD["E-co-9", "elementary", {"compositum", "exp", "degree8"}, Sqrt[1 + E^x] + Sqrt[2 + E^x] + Sqrt[3 + E^x], "corpus"],
gcD["E-co-10", "elementary", {"compositum", "log", "base-alg"}, Sqrt[x + 1] Sqrt[Log[x] + 1] + Sqrt[x], "corpus"],
gcD["E-co-11", "elementary", {"compositum", "pole", "log"}, 1/(Sqrt[Log[x]] + Sqrt[x + Log[x]]), "corpus"],
gcD["E-co-12", "elementary", {"compositum", "logpart", "log", "degree9"}, Log[Log[x]^(1/3) + (1 + Log[x])^(1/3)], "corpus"],
(* algebraic functions that are not towers of independent radicals: y^3 + y = u (Cardano) *)
gcD["E-ca-1", "elementary", {"cardano", "nonradical", "algebraic"}, (x/2 + Sqrt[1/27 + x^2/4])^(1/3) - 1/(3 (x/2 + Sqrt[1/27 + x^2/4])^(1/3)), "y^3 + y = x"],
gcD["E-ca-2", "elementary", {"cardano", "nonradical", "log"}, (Log[x]/2 + Sqrt[1/27 + Log[x]^2/4])^(1/3) - 1/(3 (Log[x]/2 + Sqrt[1/27 + Log[x]^2/4])^(1/3)), "y^3 + y = Log[x]"],
gcD["E-ca-3", "elementary", {"cardano", "nonradical", "log", "logpart"}, Log[1 + (Log[x]/2 + Sqrt[1/27 + Log[x]^2/4])^(1/3) - 1/(3 (Log[x]/2 + Sqrt[1/27 + Log[x]^2/4])^(1/3))], "y^3 + y = Log[x]"],
gcD["E-ca-4", "elementary", {"cardano", "nonradical", "exp"}, (E^x/2 + Sqrt[1/27 + E^(2 x)/4])^(1/3) - 1/(3 (E^x/2 + Sqrt[1/27 + E^(2 x)/4])^(1/3)), "y^3 + y = E^x"],
gcD["E-ca-5", "elementary", {"cardano", "nonradical", "log", "reducible"}, (Log[x]/2 + Sqrt[1/27 + Log[x]^2/4])^(1/3) + (Log[x]/2 - Sqrt[1/27 + Log[x]^2/4])^(1/3), "two cube roots whose product is constant"],
(* algebraic functions in the middle of the tower *)
gcD["E-mi-1", "elementary", {"middle", "log"}, Log[1 + Sqrt[Log[x]]], "corpus"],
gcD["E-mi-2", "elementary", {"middle", "log"}, Log[1 + Sqrt[Log[x]]]^2, "corpus"],
gcD["E-mi-3", "elementary", {"middle", "log"}, Sqrt[Log[x]] Log[1 + Sqrt[Log[x]]], "corpus"],
gcD["E-mi-4", "elementary", {"middle", "log", "nested"}, Sqrt[1 + Log[1 + Sqrt[Log[x]]]], "corpus"],
gcD["E-mi-5", "elementary", {"middle", "log", "base-alg"}, x Log[x + Sqrt[1 + x^2]]^2, "corpus"],
gcD["E-mi-6", "elementary", {"middle", "log", "base-alg", "genus1"}, Log[x + Sqrt[1 + x^3]]^2, "corpus"],
gcD["E-mi-7", "elementary", {"middle", "log", "base-alg", "genus1"}, Sqrt[1 + x^3] Log[x + Sqrt[1 + x^3]], "corpus"],
gcD["E-mi-8", "elementary", {"middle", "log", "base-alg", "genus1"}, Sqrt[x + Log[x + Sqrt[1 + x^3]]], "corpus"],
gcD["E-mi-9", "elementary", {"middle", "log", "base-alg", "nested"}, Log[Sqrt[x] + Log[1 + Sqrt[x]]], "corpus"],
gcD["E-mi-10", "elementary", {"middle", "exp", "base-alg"}, E^Sqrt[x], "corpus"],
gcD["E-mi-11", "elementary", {"middle", "exp", "base-alg", "nested"}, E^Sqrt[x + Sqrt[x]], "corpus"],
gcD["E-mi-12", "elementary", {"middle", "exp", "base-alg"}, x E^Sqrt[1 + x^2], "corpus"],
gcD["E-mi-13", "elementary", {"middle", "exp", "base-alg"}, Sqrt[1 + E^Sqrt[x]], "corpus"],
gcD["E-mi-14", "elementary", {"middle", "exp", "log"}, E^Sqrt[Log[x]], "corpus"],
gcD["E-mi-15", "elementary", {"middle", "exp", "base-alg", "logpart"}, Log[1 + E^Sqrt[x]], "corpus"],
gcD["E-mi-16", "elementary", {"middle", "exp", "height2"}, E^Sqrt[1 + E^x], "corpus"],
gcD["E-mi-17", "elementary", {"middle", "log", "exp"}, Log[1 + Sqrt[1 + E^x]]^2, "corpus"],
gcD["E-mi-18", "elementary", {"middle", "log", "exp"}, x Log[x + Sqrt[1 + E^x]], "corpus"],
gcD["E-mi-19", "elementary", {"middle", "log", "nested"}, Log[Log[x] + Sqrt[1 + Sqrt[Log[x]]]]^2, "corpus"],
gcD["E-mi-20", "elementary", {"middle", "exp", "base-alg"}, Sqrt[x] E^(x^2), "corpus"],
gcD["E-mi-21", "elementary", {"middle", "log", "compositum"}, Sqrt[1 + x] Log[Sqrt[x] + Sqrt[1 + x]]^2, "corpus"],
(* three or more monomials *)
gcD["E-h-1", "elementary", {"height3", "log"}, Sqrt[1 + Log[Log[Log[x]]]], "corpus"],
gcD["E-h-2", "elementary", {"height3", "log", "nested"}, Sqrt[Log[x] + Sqrt[Log[Log[x]]]], "corpus"],
gcD["E-h-3", "elementary", {"height3", "mixed"}, Sqrt[x + Log[1 + E^x]], "corpus"],
gcD["E-h-4", "elementary", {"height3", "mixed", "logpart"}, Log[E^x + Sqrt[Log[x] + Log[1 + x]]], "corpus"],
gcD["E-h-5", "elementary", {"height3", "exp"}, Sqrt[1 + E^E^x], "corpus"],
gcD["E-h-6", "elementary", {"height3", "exp", "nested"}, Sqrt[E^x + Sqrt[1 + E^E^x]], "corpus"],
gcD["E-h-7", "elementary", {"height3", "mixed"}, Sqrt[Log[x] + E^x] + Sqrt[Log[x]], "corpus"],
gcD["E-h-8", "elementary", {"height3", "mixed"}, x Sqrt[Log[x] + E^(x^2) + 1], "corpus"],
gcD["E-h-9", "elementary", {"height3", "mixed", "compositum"}, Sqrt[Log[x]] Sqrt[Log[1 + x]] Sqrt[x], "corpus"],
gcD["E-h-10", "elementary", {"height4", "log"}, Sqrt[Log[x] Log[1 + x] + Log[2 + x]], "corpus"],
gcD["E-h-11", "elementary", {"height3", "exp"}, Sqrt[1 + x^x], "corpus"],
gcD["E-h-12", "elementary", {"height3", "exp", "logpart"}, Log[x + Sqrt[1 + x^x]], "corpus"],
(* ramification, poles at ramified places, multiplicities *)
gcD["E-ra-1", "elementary", {"ramified", "log"}, Log[x]^(1/6), "corpus"],
gcD["E-ra-2", "elementary", {"ramified", "log"}, x (x + Log[x])^(2/7), "corpus"],
gcD["E-ra-3", "elementary", {"ramified", "exp"}, (1 + E^x)^(3/11), "corpus"],
gcD["E-ra-4", "elementary", {"ramified", "log", "nested", "degree9"}, (1 + Log[x]^(1/3))^(1/3), "corpus"],
gcD["E-ra-5", "elementary", {"ramified", "pole", "log"}, (x + Log[x])^(-7/2), "corpus"],
gcD["E-ra-6", "elementary", {"ramified", "pole", "log"}, 1/(1 + Sqrt[Log[x]])^5, "corpus"],
gcD["E-ra-7", "elementary", {"ramified", "pole", "exp"}, (x + E^x)^(-5/3), "corpus"],
gcD["E-ra-8", "elementary", {"ramified", "pole", "nested", "log"}, 1/Sqrt[Sqrt[Log[x]] + Log[x]], "corpus"],
gcD["E-ra-9", "elementary", {"ramified", "pole", "nested", "exp"}, (Sqrt[1 + E^x] - 1)^(-3/2), "corpus"],
gcD["E-ra-10", "elementary", {"ramified-special", "exp"}, Sqrt[x E^x + 1]/E^(3 x/2), "corpus"],
gcD["E-ra-11", "elementary", {"ramified-special", "exp"}, (E^x + x)^(1/3) E^(-x/3), "corpus"],
gcD["E-ra-12", "elementary", {"multiplicity", "log"}, Sqrt[1 + Log[x]]/(Log[x] - x)^4, "corpus"],
gcD["E-ra-13", "elementary", {"multiplicity", "log", "nested"}, Sqrt[1 + Sqrt[Log[x]]]/(Log[x] - 2)^3, "corpus"],
gcD["E-ra-14", "elementary", {"degree", "log", "genus"}, Sqrt[Log[x]^7 + x Log[x]^2 + 1], "corpus"],
gcD["E-ra-15", "elementary", {"ramified", "log", "cusp"}, Sqrt[(Log[x] + x)^3 (Log[x] + 1)^5], "corpus"],
(* elementary without being built as a derivative: rational parametrisations *)
gcE["E-q-1", "elementary", {"nested", "exp", "genus0"}, Sqrt[1 + Sqrt[1 + E^x]], None, "y = the integrand: E^x = y^2 (y^2 - 2), dx = 4 (y^2 - 1)/(y (y^2 - 2)) dy, a rational integrand", "corpus"],
gcE["E-q-2", "elementary", {"nested", "log", "genus0"}, Sqrt[1 + Sqrt[1 + Log[x]]]/x, None, "y = Sqrt[1 + Sqrt[1 + Log[x]]]: Log[x] = (y^2 - 1)^2 - 1, polynomial integrand", "corpus"],
gcE["E-q-3", "elementary", {"nested", "log", "genus0"}, Sqrt[Log[x] + Sqrt[1 + Log[x]]]/x, None, "s = Sqrt[1 + Log[x]]: Int 2 s Sqrt[s^2 + s - 1] ds, genus 0", "corpus"],
gcE["E-q-4", "elementary", {"compositum", "log"}, (Sqrt[Log[x]] + Sqrt[1 + Log[x]])/(x Sqrt[2 + Log[x]]), None, "a sum of two integrals over conics (the compositum has genus 1)", "corpus"],
gcE["E-q-5", "elementary", {"exp", "chebyshev"}, (1 + E^x)^(1/3), None, "[S] t = E^x: Int (1 + t)^(1/3)/t dt, genus 0", "corpus"],
gcE["E-q-6", "elementary", {"middle", "log"}, Log[1 + Sqrt[Log[x]]]/x, Log[x] Log[1 + Sqrt[Log[x]]] - Log[x]/2 + Sqrt[Log[x]] - Log[1 + Sqrt[Log[x]]], "s = Sqrt[Log[x]]: Int 2 s Log[1 + s] ds", "BRONSTEIN_PLAN.md G-mid-1"],
gcE["E-q-7", "elementary", {"height2", "exp"}, x E^x/Sqrt[1 + E^x], 2 x Sqrt[1 + E^x] - 4 Sqrt[1 + E^x] - 2 Log[(Sqrt[1 + E^x] - 1)/(Sqrt[1 + E^x] + 1)], "by parts", "corpus"],
gcE["E-q-8", "elementary", {"middle", "log", "base-alg"}, x Log[x]/Sqrt[1 + x^2], None, "by parts: Sqrt[1 + x^2] Log[x] - Int Sqrt[1 + x^2]/x, genus 0", "corpus"],
gcE["E-q-9", "elementary", {"nested", "exp", "genus0"}, 1/Sqrt[E^x + Sqrt[1 + E^x]], None, "s = Sqrt[1 + E^x]: Int 2 s/((s^2 - 1) Sqrt[s^2 + s - 1]) ds, genus 0", "corpus"],
gcE["E-q-10", "elementary", {"compositum", "log", "genus0"}, 1/(x (Sqrt[Log[x]] + Sqrt[1 + Log[x]] + 1)), None, "Sqrt[t], Sqrt[1 + t] generate a field of genus 0 (t = (s - 1/s)^2/4)", "corpus"],
gcE["E-q-11", "elementary", {"middle", "exp", "log"}, E^Sqrt[Log[x]]/x, 2 (Sqrt[Log[x]] - 1) E^Sqrt[Log[x]], "s = Sqrt[Log[x]]: Int 2 s E^s ds", "corpus"],
gcE["E-q-12", "elementary", {"middle", "log", "base-alg"}, Log[x + Sqrt[1 + x^2]]^3, None, "x = Sinh[t]: Int t^3 Cosh[t] dt", "corpus"],

(* =================================== 2. non-elementary, argument recorded == *)
gcN["N-1", "nonelementary", {"middle", "log", "dilog"}, Log[1 + Sqrt[x]]/x, "s = Sqrt[x]: Int 2 Log[1 + s]/s ds, [Li2]", "corpus"],
gcN["N-2", "nonelementary", {"middle", "exp", "base-alg"}, E^Sqrt[x]/x, "s = Sqrt[x]: Int 2 E^s/s ds, [R]", "corpus"],
gcN["N-3", "nonelementary", {"middle", "exp", "log"}, E^Sqrt[Log[x]], "x = E^(s^2): Int 2 s E^(s^2 + s) ds = E^(s^2 + s) - Int E^(s^2 + s) ds, a Gaussian", "corpus"],
gcN["N-4", "nonelementary", {"log"}, Sqrt[Log[x]], "x = E^(s^2): Int 2 s^2 E^(s^2) ds = s E^(s^2) - Int E^(s^2) ds", "classical"],
gcN["N-5", "nonelementary", {"log"}, 1/Sqrt[Log[x]], "x = E^(s^2): Int 2 E^(s^2) ds", "classical"],
gcN["N-6", "nonelementary", {"log", "holomorphic", "genus1"}, 1/(x Sqrt[1 + Log[x]^3]), "[S] t = Log[x]: dt/Sqrt[1 + t^3], [H]", "corpus"],
gcN["N-7", "nonelementary", {"exp", "holomorphic", "genus1"}, E^x/Sqrt[1 + E^(3 x)], "[S] t = E^x: dt/Sqrt[1 + t^3], [H]", "corpus"],
gcN["N-8", "nonelementary", {"nested", "log"}, Sqrt[Log[x] + Sqrt[Log[x]]], "x = E^(t^2), s^2 = t^2 + t: Int 2 t s E^(t^2) dt; [R] v = w s, w' + (2 t + (2 t + 1)/(2 (t^2 + t))) w = 2 t: a pole of w at 0 or -1 gives (1/2 - m) != 0, so w is a polynomial divisible by t (t + 1), of degree >= 2, and 2 t w has degree >= 3", "corpus"],
gcN["N-9", "nonelementary", {"middle", "exp", "nested", "base-alg"}, E^Sqrt[x + Sqrt[x]], "s = Sqrt[x + Sqrt[x]], r = Sqrt[s^2 + 1/4], Sqrt[x] = r - 1/2: the integral is Int 2 s E^s ds - Int s E^s/r ds; [R] v = w r for the second: w' + (1 + s/r^2) w = s/r^2; at s^2 = -1/4 a pole of order m gives 1/2 - m != 0, so w is a polynomial; comparing degrees w is constant, then w = 0 and w = 1", "BRONSTEIN_PLAN.md"],
gcN["N-10", "nonelementary", {"exp", "height2"}, x^x, "[R] over C(x, Log[x]): v' + (1 + Log[x]) v = 1 has no solution (degree in Log[x])", "Liouville"],
gcN["N-11", "nonelementary", {"transcendental"}, Log[x]/(1 + x), "[Li2]", "classical"],
gcN["N-12", "nonelementary", {"transcendental"}, Log[Log[x]], "x Log[Log[x]] - Int 1/Log[x]", "classical"],
gcN["N-13", "nonelementary", {"exp", "base-alg"}, Sqrt[x] E^x, "s = Sqrt[x]: Int 2 s^2 E^(s^2) ds", "classical"],
gcN["N-14", "nonelementary", {"log", "base-alg", "genus1"}, Log[x]/Sqrt[1 + x^3], "[L]: dx/Sqrt[1 + x^3] = dv + c dx/x; the residue at x = 0 gives c = 0, then dv is holomorphic", "corpus"],
gcN["N-15", "nonelementary", {"log", "base-alg"}, Log[x]/Sqrt[1 + x^2], "[L]: 1/Sqrt[1 + x^2] = v' + c/x; no pole at x = 0 gives c = 0, but the residues at the two places at infinity are +-1", "corpus"],
gcN["N-16", "nonelementary", {"middle", "log", "base-alg", "dilog"}, Log[x + Sqrt[1 + x^2]]/x, "x = Sinh[t]: Int t Coth[t] dt = t Log[1 - E^(-2 t)] + t^2/2 - Int Log[1 - E^(-2 t)] dt, [Li2]", "corpus"],
gcN["N-17", "nonelementary", {"residue", "log", "base-alg"}, 1/(Sqrt[x] + Log[x]), "residue 1/(1/x + 1/(2 Sqrt[x])) at Log[x] = -Sqrt[x] is not constant", "corpus"],
gcN["N-18", "nonelementary", {"log", "ramified"}, 1/(1 + Sqrt[Log[x]]), "x = E^(s^2): Int 2 s E^(s^2)/(1 + s) ds; [R] v' + 2 s v = 2 s/(1 + s): a simple pole at -1 is impossible", "corpus"],
gcN["N-19", "nonelementary", {"log"}, Sqrt[x + Log[x]], "no residues; the expansion at Log[x] = Infinity forces v = x Sqrt[x + Log[x]], whose derivative is not f", "corpus"],
gcN["N-20", "nonelementary", {"log"}, 1/(x Sqrt[x + Log[x]]), "no residues; v = c Sqrt[x + Log[x]] with c constant, and c (x + 1)/2 = 1 is impossible", "corpus"],
gcN["N-21", "nonelementary", {"exp", "log"}, E^(Log[x]^2), "x = E^t: Int E^(t^2 + t) dt", "corpus"],
gcN["N-22", "nonelementary", {"compositum", "log", "holomorphic"}, 1/(x Sqrt[Log[x]] Sqrt[1 + Log[x]] Sqrt[2 + Log[x]]), "[S], [H] on Y^2 = t (t + 1) (t + 2)", "corpus"],
gcN["N-23", "nonelementary", {"compositum", "log", "chebyshev"}, Sqrt[Log[x]] (1 + Log[x])^(1/3)/x, "[S], [C]: m = 1/2, p = 1/3", "corpus"],
gcN["N-24", "nonelementary", {"compositum", "exp", "chebyshev", "ramified-special"}, E^(x/2) (1 + E^x)^(1/3), "[S], [C]: m = -1/2, p = 1/3", "corpus"],
gcN["N-25", "nonelementary", {"height2", "exp", "dilog"}, x/Sqrt[1 + E^x], "s = Sqrt[1 + E^x]: Int 2 Log[s^2 - 1]/(s^2 - 1) ds = elementary - 2 Int Log[s - 1]/(s + 1) ds, [Li2]", "corpus"],
gcN["N-26", "nonelementary", {"middle", "exp", "log", "dilog"}, Log[1 + Sqrt[1 + E^x]], "s = Sqrt[1 + E^x]: Int Log[1 + s] (1/(s - 1) + 1/(s + 1)) ds, [Li2]", "corpus"],
gcN["N-27", "nonelementary", {"exp", "second-kind", "genus1"}, 1/(E^x Sqrt[1 + E^(3 x)]), "[S]: dt/(t^2 Y) = -d(Y/t) + t dt/(2 Y), and t dt/Y has one pole, of order 2, at infinity: a primitive would be a function with one simple pole on a curve of genus 1", "corpus"],
gcN["N-28", "nonelementary", {"exp-of-logs", "constants"}, x^Sqrt[2]/(1 + x), "[R]: v' + Sqrt[2] v/x = 1/(1 + x): no simple pole at -1", "corpus"],
gcN["N-29", "nonelementary", {"exp-of-logs", "constants", "base-alg"}, x^Sqrt[2] Sqrt[1 + x], "[R] v = w Sqrt[1 + x]: w is a polynomial divisible by x (x + 1), and the leading coefficient d + Sqrt[2] + 1/2 != 0", "corpus"],
gcN["N-30", "nonelementary", {"exp-of-logs", "constants", "holomorphic"}, x^(Sqrt[2] - 1)/Sqrt[1 + x^(3 Sqrt[2])], "[S] t = x^Sqrt[2]: dt/(Sqrt[2] Sqrt[1 + t^3]), [H]", "corpus"],
gcN["N-31", "nonelementary", {"height3", "holomorphic", "log"}, 1/(x Log[x] Sqrt[1 + Log[Log[x]]^3]), "[S] t = Log[Log[x]], [H]", "corpus"],
gcN["N-32", "nonelementary", {"height3", "holomorphic", "exp"}, E^x E^E^x/Sqrt[1 + E^(3 E^x)], "[S] t = E^E^x, [H]", "corpus"],
gcN["N-33", "nonelementary", {"height2", "holomorphic", "genus1"}, E^x/((1 + E^x) Sqrt[1 + Log[1 + E^x]^3]), "[S] t = Log[1 + E^x], [H]", "corpus"],
gcN["N-34", "nonelementary", {"middle", "holomorphic", "base-alg"}, 1/(Sqrt[1 + x^2] Sqrt[1 + Log[x + Sqrt[1 + x^2]]^3]), "[S] t = Log[x + Sqrt[1 + x^2]], [H]", "corpus"],
gcN["N-35", "nonelementary", {"middle", "holomorphic", "nested"}, 1/(x Sqrt[Log[x]] Sqrt[1 + Log[x]^(3/2)]), "[S] s = Sqrt[Log[x]]: 2 ds/Sqrt[1 + s^3], [H]", "corpus"],
gcN["N-36", "nonelementary", {"nested", "genus1", "algebraic"}, 1/(Sqrt[x] Sqrt[1 + x^(3/2)]), "s = Sqrt[x]: 2 ds/Sqrt[1 + s^3], [H]", "corpus"],
gcN["N-37", "nonelementary", {"algebraic", "nested", "genus1"}, (x + Sqrt[1 + x^2])/(Sqrt[1 + x^2] Sqrt[1 + (x + Sqrt[1 + x^2])^3]), "[S] u = x + Sqrt[1 + x^2] (x = (u - 1/u)/2): du/Sqrt[1 + u^3], [H]", "corpus"],
gcN["N-38", "nonelementary", {"log", "exp", "height2"}, E^x Log[x], "E^x Log[x] - Int E^x/x", "classical"],
gcN["N-39", "nonelementary", {"log", "nested", "residue"}, 1/(x + Sqrt[Log[x] + Sqrt[Log[x]]]), "s = Sqrt[Log[x]], y^2 = s^2 + s; at y = -x, s^2 + s = x^2, the residue is 1/D(x + y) = 1/(1 - (2 s + 1)/(4 x^2 s)), not constant", "corpus"],
gcN["N-40", "nonelementary", {"exp", "nested", "residue"}, 1/(x - Sqrt[1 + Sqrt[1 + E^x]]), "at y = x, y^2 = 1 + s, s^2 = 1 + E^x, s = x^2 - 1, the residue is 1/D(x - y) = 1/(1 - (s^2 - 1)/(4 s x)), not constant", "corpus"],

(* ============================== 3. near misses: pairs differing by a term == *)
gcN["M-1b", "nearmiss", {"pair:M-1", "middle", "dilog"}, Log[1 + Sqrt[Log[x]]]/(x Log[x]), "s = Sqrt[Log[x]]: Int 2 Log[1 + s]/s ds, [Li2]; neighbour E-q-6", "corpus"],
gcE["M-1a", "nearmiss", {"pair:M-1", "middle"}, Log[1 + Sqrt[Log[x]]]/(x Sqrt[Log[x]]), 2 (1 + Sqrt[Log[x]]) Log[1 + Sqrt[Log[x]]] - 2 Sqrt[Log[x]], "Int 2 Log[1 + s] ds", "corpus"],
gcE["M-2a", "nearmiss", {"pair:M-2", "exp", "genus1", "torsion", "special-place"}, 1/Sqrt[1 + E^(3 x)], Log[(Sqrt[1 + E^(3 x)] - 1)/(Sqrt[1 + E^(3 x)] + 1)]/3, "checked by differentiation", "classical"],
gcN["M-2b", "nearmiss", {"pair:M-2", "exp", "genus1"}, (1 + E^x)/Sqrt[1 + E^(3 x)], "M-2a + N-7, [sum]", "corpus"],
gcE["M-3a", "nearmiss", {"pair:M-3", "exp", "chebyshev", "genus1", "torsion"}, E^x/(1 + E^(3 x))^(1/3), None, "[S], [C]: (m + 1)/n + p = 1/3 - 1/3 = 0", "corpus"],
gcN["M-3b", "nearmiss", {"pair:M-3", "exp", "chebyshev", "genus1"}, E^x/(1 + E^(3 x))^(2/3), "[S], [C]: 1/3 - 2/3 is no integer", "corpus"],
gcE["M-4a", "nearmiss", {"pair:M-4", "log", "chebyshev", "genus1", "torsion"}, 1/(x (1 + Log[x]^3)^(1/3)), None, "[S], [C]", "corpus"],
gcN["M-4b", "nearmiss", {"pair:M-4", "log", "chebyshev"}, (1 + Log[x]^3)^(1/3)/x, "[S], [C]: 1/3 + 1/3 is no integer", "corpus"],
gcE["M-5a", "nearmiss", {"pair:M-5", "nested", "log"}, D[x Sqrt[Log[x] + Sqrt[Log[x]]], x], x Sqrt[Log[x] + Sqrt[Log[x]]], "derivative", "corpus"],
gcN["M-5b", "nearmiss", {"pair:M-5", "nested", "log"}, D[x Sqrt[Log[x] + Sqrt[Log[x]]], x] + Sqrt[Log[x] + Sqrt[Log[x]]], "M-5a + N-8, [sum]", "corpus"],
gcE["M-6a", "nearmiss", {"pair:M-6", "log"}, D[x Sqrt[x + Log[x]], x], x Sqrt[x + Log[x]], "derivative: Sqrt[x + Log[x]] + (x + 1)/(2 Sqrt[x + Log[x]])", "corpus"],
gcN["M-6b", "nearmiss", {"pair:M-6", "log"}, Sqrt[x + Log[x]] + x/(2 Sqrt[x + Log[x]]), "M-6a - 1/(2 Sqrt[x + Log[x]]); no residues, and by the expansion at infinity v = c Sqrt[x + Log[x]] would need c (x + 1)/x = 1", "corpus"],
gcE["M-7a", "nearmiss", {"pair:M-7", "exp", "height2"}, x^x (1 + Log[x]), x^x, "derivative", "classical"],
gcN["M-7b", "nearmiss", {"pair:M-7", "exp", "height2"}, x^x (2 + Log[x]), "M-7a + x^x, [sum] with N-10", "corpus"],
gcE["M-8a", "nearmiss", {"pair:M-8", "middle", "base-alg"}, Log[x + Sqrt[1 + x^2]]/Sqrt[1 + x^2], Log[x + Sqrt[1 + x^2]]^2/2, "derivative", "corpus"],
gcN["M-8b", "nearmiss", {"pair:M-8", "middle", "base-alg"}, Log[1 + x + Sqrt[1 + x^2]]/Sqrt[1 + x^2], "u = x + Sqrt[1 + x^2]: Int Log[1 + u]/u du, [Li2]", "corpus"],
gcE["M-9a", "nearmiss", {"pair:M-9", "nested", "exp"}, D[E^x Sqrt[1 + Sqrt[1 + E^x]], x], E^x Sqrt[1 + Sqrt[1 + E^x]], "derivative", "corpus"],
gcN["M-9b", "nearmiss", {"pair:M-9", "nested", "exp"}, D[E^x Sqrt[1 + Sqrt[1 + E^x]], x] + x Sqrt[1 + Sqrt[1 + E^x]], "[sum] with Int x y dx, y = Sqrt[1 + Sqrt[1 + E^x]]: x = 2 Log[y] + Log[y^2 - 2], y dx = 4 (y^2 - 1)/(y^2 - 2) dy; by [L] for Log[y] over C(y, Log[y^2 - 2]) the coefficient 8 (y^2 - 1)/(y^2 - 2) would be v' + c/y, v = v0 + c1 Log[y^2 - 2], v0 in C(y), but its residues at y = +-Sqrt[2] are opposite and those of c1 D Log[y^2 - 2] equal", "corpus"],
gcE["M-10a", "nearmiss", {"pair:M-10", "log", "genus1"}, D[Sqrt[1 + Log[x]^3], x], Sqrt[1 + Log[x]^3], "derivative: 3 Log[x]^2/(2 x Sqrt[1 + Log[x]^3])", "corpus"],
gcN["M-10b", "nearmiss", {"pair:M-10", "log", "genus1", "second-kind"}, Log[x]/(x Sqrt[1 + Log[x]^3]), "[S]: t dt/Y has one pole, of order 2: a primitive would have one simple pole on a curve of genus 1", "corpus"],
gcE["M-11a", "nearmiss", {"pair:M-11", "residue", "log", "nested"}, D[Log[x + Sqrt[Log[x] + Sqrt[Log[x]]]], x] + 1/x, Log[x + Sqrt[Log[x] + Sqrt[Log[x]]]] + Log[x], "derivative", "corpus"],
gcN["M-11b", "nearmiss", {"pair:M-11", "log", "nested"}, D[Log[x + Sqrt[Log[x] + Sqrt[Log[x]]]], x] + 1/Log[x], "[sum] with Int 1/Log[x]", "corpus"],
gcE["M-12a", "nearmiss", {"pair:M-12", "residue", "log"}, 1/(x (Log[x] - 1) Sqrt[Log[x]]), Log[(Sqrt[Log[x]] - 1)/(Sqrt[Log[x]] + 1)], "checked by differentiation", "corpus"],
gcN["M-12b", "nearmiss", {"pair:M-12", "residue", "log"}, 1/((x Log[x] - 1) Sqrt[Log[x]]), "residue at Log[x] = 1/x: (1/x) Sqrt[x]/(1/x + 1/x^2) = x^(3/2)/(x + 1) up to sign, not constant", "corpus"],
gcE["M-13a", "nearmiss", {"pair:M-13", "exp", "middle", "log"}, Log[1 + Sqrt[1 + E^x]] E^x, None, "s = Sqrt[1 + E^x]: Int 2 s Log[1 + s] ds", "corpus"],
gcN["M-13b", "nearmiss", {"pair:M-13", "exp", "middle", "log"}, Log[1 + Sqrt[1 + E^x]] (1 + E^x), "M-13a + N-26, [sum]", "corpus"],
gcE["M-14a", "nearmiss", {"pair:M-14", "nested", "genus1", "log"}, Log[x]^(1/2)/(x Sqrt[1 + Log[x]^(3/2)]), 4 Sqrt[1 + Log[x]^(3/2)]/3, "checked by differentiation", "corpus"],
gcN["M-14b", "nearmiss", {"pair:M-14", "nested", "genus1", "log"}, 1/(x Sqrt[1 + Log[x]^(3/2)]), "s = Sqrt[Log[x]]: 2 s ds/Sqrt[1 + s^3], second kind as M-10b", "corpus"],

(* ============================================ 4. logarithmic part: traps == *)
(* the classical torsion order 3 and 6 on Y^2 = t^3 + 1 *)
gcE["L-3a", "logpart", {"torsion:3", "genus1", "log"}, 1/(x Log[x] Sqrt[1 + Log[x]^3]), Log[(Sqrt[1 + Log[x]^3] - 1)/(Sqrt[1 + Log[x]^3] + 1)]/3, "checked by differentiation", "classical"],
gcD["L-6a", "logpart", {"torsion:6", "genus1", "log"}, Log[(Sqrt[1 + Log[x]^3] - 2 Log[x] + 1)^3/(Sqrt[1 + Log[x]^3] + 1)]/6, "the point (2, 3) of order 6 on Y^2 = t^3 + 1"],
gcN["L-6b", "logpart", {"torsion:6", "genus1", "log"}, D[Log[(Sqrt[1 + Log[x]^3] - 2 Log[x] + 1)^3/(Sqrt[1 + Log[x]^3] + 1)]/6, x] + 1/(x Sqrt[1 + Log[x]^3]), "L-6a + N-6, [sum]", "corpus"],
(* Tate normal form: orders 4 to 12, over a logarithm *)
gcD["L-T4", "logpart", {"torsion:4", "genus1", "log"}, gcTateLog["4", Log[x]], "Kubert, X_1(4)"],
gcD["L-T5", "logpart", {"torsion:5", "genus1", "log"}, gcTateLog["5", Log[x]], "Kubert, X_1(5)"],
gcD["L-T6", "logpart", {"torsion:6", "genus1", "log"}, gcTateLog["6", Log[x]], "Kubert, X_1(6)"],
gcE["L-T7", "logpart", {"torsion:7", "genus1", "log", "pair:T7"}, (5 Log[x] - 28)/(x Log[x] Sqrt[16 + 8 Log[x] - 15 Log[x]^2 + 4 Log[x]^3]), gcTateLog["7", Log[x]], "checked by differentiation", "Kubert, X_1(7)"],
gcN["L-T7b", "logpart", {"torsion:7", "genus1", "log", "pair:T7"}, (4 Log[x] - 28)/(x Log[x] Sqrt[16 + 8 Log[x] - 15 Log[x]^2 + 4 Log[x]^3]), "L-T7 - dt/Y, [T]", "corpus"],
gcE["L-T8", "logpart", {"torsion:8", "genus1", "log"}, (7 Log[x] - 24)/(x Log[x] Sqrt[9 + 3 Log[x] - 47 Log[x]^2/4 + 4 Log[x]^3]), gcTateLog["8", Log[x]], "checked by differentiation", "Kubert, X_1(8)"],
gcE["L-T9", "logpart", {"torsion:9", "genus1", "log"}, 9 (Log[x] - 12)/(x Log[x] Sqrt[144 + 72 Log[x] - 39 Log[x]^2 + 4 Log[x]^3]), gcTateLog["9", Log[x]], "checked by differentiation", "Kubert, X_1(9)"],
gcE["L-T10", "logpart", {"torsion:10", "genus1", "log"}, 12 (Log[x] - 20)/(x Log[x] Sqrt[576 + 240 Log[x] - 71 Log[x]^2 + 4 Log[x]^3]), gcTateLog["10", Log[x]], "checked by differentiation", "Kubert, X_1(10)"],
gcE["L-T12", "logpart", {"torsion:12", "genus1", "log", "pair:T12"}, 2 (31 Log[x] - 1260)/(x Log[x] Sqrt[44100 - 18060 Log[x] + 1009 Log[x]^2 + 4 Log[x]^3]), gcTateLog["12", Log[x]], "checked by differentiation", "Kubert, X_1(12)"],
gcN["L-T12b", "logpart", {"torsion:12", "genus1", "log", "pair:T12"}, 2 (30 Log[x] - 1260)/(x Log[x] Sqrt[44100 - 18060 Log[x] + 1009 Log[x]^2 + 4 Log[x]^3]), "L-T12 - 2 dt/Y, [T]", "corpus"],
(* the same over an exponential: the residues sit at the special place t = 0 *)
gcE["L-X5", "logpart", {"torsion:5", "genus1", "exp", "special-residue", "pair:X5"}, (E^x - 10)/Sqrt[4 + 4 E^x - 7 E^(2 x) + 4 E^(3 x)], gcTateLog["5", E^x], "checked by differentiation", "Kubert, X_1(5)"],
gcN["L-X5b", "logpart", {"torsion:5", "genus1", "exp", "special-residue", "pair:X5"}, (2 E^x - 10)/Sqrt[4 + 4 E^x - 7 E^(2 x) + 4 E^(3 x)], "L-X5 + dt/Y, [T]", "corpus"],
gcE["L-X7", "logpart", {"torsion:7", "genus1", "exp", "special-residue"}, (5 E^x - 28)/Sqrt[16 + 8 E^x - 15 E^(2 x) + 4 E^(3 x)], gcTateLog["7", E^x], "checked by differentiation", "Kubert, X_1(7)"],
gcE["L-X12", "logpart", {"torsion:12", "genus1", "exp", "special-residue"}, 2 (31 E^x - 1260)/Sqrt[44100 - 18060 E^x + 1009 E^(2 x) + 4 E^(3 x)], gcTateLog["12", E^x], "checked by differentiation", "Kubert, X_1(12)"],
gcN["L-Xinf", "logpart", {"torsion:infinite", "genus1", "exp", "special-residue"}, 1/Sqrt[(E^x + 3)^3 - 2], "[S], [T]: dt/(t Y) on Y^2 = (t + 3)^3 - 2, the point (0, 5) has infinite order (Nagell-Lutz: 25 does not divide 108)", "corpus"],
(* infinite order *)
gcN["L-i1", "logpart", {"torsion:infinite", "genus1", "log"}, 1/(x (Log[x] - 3) Sqrt[Log[x]^3 - 2]), "[S], [T]: (3, 5) on Y^2 = t^3 - 2 (Nagell-Lutz: 25 does not divide 108)", "corpus"],
gcN["L-i2", "logpart", {"torsion:infinite", "genus1", "log"}, 1/(x (Log[x] + 4) Sqrt[Log[x]^3 - 25 Log[x]]), "[S], [T]: (-4, 6) on Y^2 = t^3 - 25 t (36 does not divide 4 25^3)", "corpus"],
gcD["L-i3", "logpart", {"torsion:infinite", "genus1", "log", "cancelling", "pair:i3"}, Log[(Sqrt[Log[x]^3 - 2] - 5 - 27 (Log[x] - 3)/10)/(Sqrt[Log[x]^3 - 2] + 5 + 27 (Log[x] - 3)/10)], "the tangent at (3, 5): residues 2 at P, 1 at -2 P, both points of infinite order, the divisor principal"],
gcN["L-i4", "logpart", {"torsion:infinite", "genus1", "log", "pair:i3"}, D[Log[(Sqrt[Log[x]^3 - 2] - 5 - 27 (Log[x] - 3)/10)/(Sqrt[Log[x]^3 - 2] + 5 + 27 (Log[x] - 3)/10)], x] + 1/(x (Log[x] - 3) Sqrt[Log[x]^3 - 2]), "L-i3 + L-i1, [sum]", "corpus"],
(* curves over a non-constant field k: the family of curves varies with x *)
gcD["L-v3", "logpart", {"torsion:3", "genus1", "log", "varying"}, Log[(Sqrt[Log[x]^3 + (x Log[x] + 1)^2] - x Log[x] - 1)/(Sqrt[Log[x]^3 + (x Log[x] + 1)^2] + x Log[x] + 1)], "Y^2 = t^3 + (x t + 1)^2, divisor 3 (P - (-P))"],
gcD["L-v3s", "logpart", {"torsion:3", "genus1", "log", "varying"}, Log[(Sqrt[Log[x]^3 + x^2] - x)/(Sqrt[Log[x]^3 + x^2] + x)], "Y^2 = t^3 + x^2"],
gcN["L-vi", "logpart", {"torsion:infinite", "genus1", "log", "varying"}, 1/(Log[x] Sqrt[Log[x]^3 + Log[x] + x^2]), "residues +-1 at (0, +-x) on Y^2 = t^3 + t + x^2; at x = 1 the point (0, 1) has infinite order (2 P has the abscissa 1/4), hence generically, [T]", "corpus"],
gcD["L-v5", "logpart", {"torsion:5", "genus1", "log", "varying"}, Log[(gcA5[x, Log[x]] + (1 + Log[x]) Sqrt[gcG5[x, Log[x]]])/(gcA5[x, Log[x]] - (1 + Log[x]) Sqrt[gcG5[x, Log[x]]])], "the universal curve over X_1(5) at d = x"],
gcD["L-v7", "logpart", {"torsion:7", "genus1", "log", "varying"}, Log[(gcA7[x, Log[x]] + (Log[x]^2 + x^2 + Log[x] (1 + 2 x)) Sqrt[gcG7[x, Log[x]]])/(gcA7[x, Log[x]] - (Log[x]^2 + x^2 + Log[x] (1 + 2 x)) Sqrt[gcG7[x, Log[x]]])], "the universal curve over X_1(7) at d = x"],
gcD["L-v3e", "logpart", {"torsion:3", "genus1", "exp", "varying", "special-residue"}, Log[(Sqrt[E^(3 x) + x^2] - x)/(Sqrt[E^(3 x) + x^2] + x)], "Y^2 = t^3 + x^2 over E^x"],
gcD["L-v5e", "logpart", {"torsion:5", "genus1", "exp", "varying", "special-residue"}, Log[(gcA5[x, E^x] + (1 + E^x) Sqrt[gcG5[x, E^x]])/(gcA5[x, E^x] - (1 + E^x) Sqrt[gcG5[x, E^x]])], "the universal curve over X_1(5) at d = x, t = E^x"],
(* higher genus *)
gcD["L-g2", "logpart", {"torsion:5", "genus2", "log"}, Log[(Sqrt[Log[x]^5 + (Log[x] + 1)^2] - Log[x] - 1)/(Sqrt[Log[x]^5 + (Log[x] + 1)^2] + Log[x] + 1)], "Y^2 = t^5 + (t + 1)^2"],
gcD["L-g2v", "logpart", {"torsion:5", "genus2", "log", "varying"}, Log[(Sqrt[Log[x]^5 + (x Log[x] + 1)^2] - x Log[x] - 1)/(Sqrt[Log[x]^5 + (x Log[x] + 1)^2] + x Log[x] + 1)], "Y^2 = t^5 + (x t + 1)^2"],
gcD["L-g3", "logpart", {"torsion:7", "genus3", "log"}, Log[(Sqrt[Log[x]^7 + (Log[x] + 1)^2] - Log[x] - 1)/(Sqrt[Log[x]^7 + (Log[x] + 1)^2] + Log[x] + 1)], "Y^2 = t^7 + (t + 1)^2"],
gcE["L-inf3", "logpart", {"torsion:3", "genus2", "log", "special-residue"}, (3 Log[x]^2 + 1)/(x Sqrt[(Log[x]^3 + Log[x] + 1)^2 - 4]), Log[Log[x]^3 + Log[x] + 1 + Sqrt[(Log[x]^3 + Log[x] + 1)^2 - 4]], "residues only over Log[x] = Infinity", "corpus"],
gcD["L-inf3v", "logpart", {"torsion:3", "genus2", "log", "special-residue", "varying"}, Log[Log[x]^3 + x Log[x] + 1 + Sqrt[(Log[x]^3 + x Log[x] + 1)^2 - 4]], "residues only over Log[x] = Infinity"],
gcE["L-inf3e", "logpart", {"torsion:3", "genus2", "exp", "special-residue"}, (3 E^(3 x) + E^x)/Sqrt[(E^(3 x) + E^x + 1)^2 - 4], Log[E^(3 x) + E^x + 1 + Sqrt[(E^(3 x) + E^x + 1)^2 - 4]], "checked by differentiation", "corpus"],
gcD["L-inf3ev", "logpart", {"torsion:3", "genus2", "exp", "special-residue", "varying"}, Log[E^(3 x) + x E^x + 1 + Sqrt[(E^(3 x) + x E^x + 1)^2 - 4]], "corpus"],
gcD["L-pic", "logpart", {"torsion:3", "genus1", "log", "cubic"}, Log[(1 + Log[x]^3)^(1/3) - Log[x]], "flex at infinity of Y^3 = t^3 + 1"],
gcD["L-bi", "logpart", {"torsion", "nested", "genus1", "log"}, Log[(Sqrt[1 + Log[x]^(3/2)] - 1)/(Sqrt[1 + Log[x]^(3/2)] + 1)], "Y^2 = s^3 + 1, s = Sqrt[Log[x]]"],
gcD["L-al3", "logpart", {"torsion:3", "genus1", "log", "varying", "base-alg"}, Log[(Sqrt[Log[x]^3 + (Sqrt[x] Log[x] + 1)^2] - Sqrt[x] Log[x] - 1)/(Sqrt[Log[x]^3 + (Sqrt[x] Log[x] + 1)^2] + Sqrt[x] Log[x] + 1)], "torsion over k = Q(Sqrt[x])"],
gcD["L-al7", "logpart", {"torsion:7", "genus3", "log", "varying", "base-alg"}, Log[(Sqrt[Log[x]^7 + (Sqrt[x] Log[x] + 1)^2] - Sqrt[x] Log[x] - 1)/(Sqrt[Log[x]^7 + (Sqrt[x] Log[x] + 1)^2] + Sqrt[x] Log[x] + 1)], "torsion of order 7 over k = Q(Sqrt[x]): beyond the small multiples"],
gcN["L-ali", "logpart", {"torsion:infinite", "genus1", "log", "varying", "base-alg"}, 1/(Sqrt[x] Log[x] Sqrt[Log[x]^3 + Log[x] + x]), "as L-vi with (0, Sqrt[x]) on Y^2 = t^3 + t + x, which is rational over k = Q(Sqrt[x]); residue x/(Sqrt[x] Sqrt[x]) = 1", "corpus"],
(* residues in number fields, independent residues *)
gcD["L-nf1", "logpart", {"residue-field", "log"}, Sqrt[2] Log[Log[x] + Sqrt[1 + Log[x]]], "corpus"],
gcD["L-nf2", "logpart", {"residue-field", "independent", "log"}, Log[x + Sqrt[Log[x]]] + Sqrt[2] Log[1 + Sqrt[Log[x]]], "corpus"],
gcE["L-nf3", "logpart", {"residue-field", "log"}, 1/(x (Log[x]^2 - 2) Sqrt[1 + Log[x]]), None, "[S], genus 0", "corpus"],
gcE["L-nf4", "logpart", {"residue-field", "exp"}, 1/((E^(2 x) + 1) Sqrt[1 + E^x]), None, "[S], genus 0", "corpus"],
gcE["L-nf5", "logpart", {"residue-field", "log", "degree5"}, 1/(x (Log[x]^5 + Log[x] + 1)), None, "[S], rational", "corpus"],
gcE["L-nf6", "logpart", {"residue-field", "log", "nested"}, 1/(x (Log[x]^2 + 1) Sqrt[1 + Sqrt[Log[x]]]), None, "y = Sqrt[1 + Sqrt[Log[x]]]: rational", "corpus"],
gcD["L-nf7", "logpart", {"residue-field", "independent", "exp"}, Log[E^x + Sqrt[1 + E^x]] + 2^(1/3) Log[x + Sqrt[1 + E^x]], "corpus"],
gcD["L-nf8", "logpart", {"residue-field", "independent", "genus1", "torsion", "log"}, Log[(Sqrt[1 + Log[x]^3] - 1)/(Sqrt[1 + Log[x]^3] + 1)] + Sqrt[2] Log[(Sqrt[1 + Log[x]^3] - 2 Log[x] + 1)^3/(Sqrt[1 + Log[x]^3] + 1)], "two torsion divisors with independent residues"],
gcN["L-nf9", "logpart", {"residue-field", "independent", "genus1", "torsion:infinite", "log"}, D[Log[Sqrt[Log[x]^3 - 25 Log[x]] - Log[x]], x] + Sqrt[2]/(x (Log[x] + 4) Sqrt[Log[x]^3 - 25 Log[x]]), "[T] with b = {1, Sqrt[2]}: the second divisor is that of L-i2", "corpus"],
(* exponents that are combinations of logarithms: [B90] pp. 155-157 *)
gcE["L-xs1", "logpart", {"exp-of-logs", "constants"}, x^Sqrt[2], x^(1 + Sqrt[2])/(1 + Sqrt[2]), "power rule", "corpus"],
gcE["L-xs2", "logpart", {"exp-of-logs", "constants", "special-residue"}, Sqrt[1 + x^Sqrt[2]]/x, None, "[S] t = x^Sqrt[2]: Int Sqrt[1 + t]/(Sqrt[2] t) dt", "[B90] p. 155"],
gcD["L-xs3", "logpart", {"exp-of-logs", "constants"}, Log[x + Sqrt[1 + x^Sqrt[2]]], "[B90] p. 155"],
gcD["L-xs4", "logpart", {"exp-of-logs", "constants", "torsion:3", "genus1", "varying"}, Log[(Sqrt[x^(3 Sqrt[2]) + x^2] - x)/(Sqrt[x^(3 Sqrt[2]) + x^2] + x)], "[B90] p. 155"],
gcD["L-xs5", "logpart", {"exp-of-logs", "constants"}, Sqrt[x + x^Sqrt[2] (1 + x)^Sqrt[3]], "[B90] p. 155"],
gcD["L-xs6", "logpart", {"exp-of-logs", "constants", "special-residue"}, Log[(Sqrt[1 + x^Sqrt[2]] - 1)/(Sqrt[1 + x^Sqrt[2]] + 1)], "[B90] p. 155"],
gcE["L-xs7", "logpart", {"exp-of-logs", "constants", "I"}, x^I/(x + x^(1 + 2 I)), None, "[S] t = x^I: Int dt/(I (1 + t^2))", "corpus"],
gcD["L-un1", "logpart", {"units", "log"}, Log[Log[x] + Sqrt[Log[x]^2 + x]], "logarithms of units: residues only at infinity"],
gcD["L-un2", "logpart", {"units", "exp"}, Log[E^x + Sqrt[E^(2 x) + x]], "corpus"],
gcD["L-tr", "logpart", {"trace", "log", "nested"}, Log[Log[x] + x] + Log[1 + Sqrt[1 + Sqrt[Log[x]]]] + Log[Log[Log[x]]], "logarithms in k(th), in K and in the field below"],

(* ============ 6. the Risch equation over a curve (Part G, G4 - G8) ======== *)
(* D[v E^w, x]: v is the solution of z' + w' z = g; the pole orders of v are
   the largest the equation allows, so a bound that is one too small gives a
   false certificate                                                           *)
gcD["R-1", "elementary", {"rde", "base-alg", "normal-pole"}, E^Sqrt[1 + x^3]/x^4, "pole of g one higher than of v"],
gcD["R-2", "elementary", {"rde", "base-alg", "ramified-pole"}, E^x/(1 + x^3)^(5/2), "pole at a ramified place"],
gcD["R-3", "elementary", {"rde", "base-alg", "genus1"}, (x^2 + Sqrt[1 + x^3]) E^(x Sqrt[1 + x^3]), "genus 1 in exponent and coefficient"],
gcD["R-4", "elementary", {"rde", "base-alg", "nested"}, Sqrt[x + Sqrt[x]] E^(x + Sqrt[x]), "[B90] Thm 2 on a nested radical"],
gcD["R-5", "elementary", {"rde", "base-alg", "nested", "pole"}, E^Sqrt[x + Sqrt[x]]/(x + Sqrt[x])^(3/2), "corpus"],
gcD["R-6", "elementary", {"rde", "exceptional-residue"}, x^-3 E^(x + 5 Log[x]), "f = 1 + 5/x: v = x^-3"],
gcD["R-7", "elementary", {"rde", "exceptional-residue"}, x^-5 E^(x^2 + 5 Log[x]) + x E^(x^2), "f = 2 x + 5/x, v = x^-5 the exceptional order"],
gcD["R-8", "elementary", {"rde", "exceptional-residue", "base-alg", "genus1"}, (1 + x^3)^(-3/2) E^(x^2 + 3 Log[Sqrt[1 + x^3]]) Sqrt[x], "f = 2 x + 9 x^2/(2 (1 + x^3)), residue 3/2 at a ramified place"],
gcD["R-9", "elementary", {"rde", "exceptional-residue", "log"}, Log[x]^-4 E^(x + 4 Log[Log[x]]) (1 + Log[x]), "f = 1 + 4/(x Log[x]): the exceptional order 4 at Log[x] = 0"],
gcD["R-10", "elementary", {"rde", "exceptional-residue", "log", "nested"}, E^(x^2 + 2 Log[1 + Sqrt[Log[x]]])/(1 + Sqrt[Log[x]])^2, "D[u]/u of an algebraic function in f"],
gcD["R-11", "elementary", {"rde", "exceptional-order", "log"}, Log[x]^3 E^(x - 3 Log[Log[x]]) + E^x Log[x], "[f]_e = -3 eta at Log[x] = Infinity"],
gcD["R-12", "elementary", {"rde", "exceptional-order", "exp", "special-place"}, E^(-4 x) E^E^x (1 + x), "v = E^(-4x), pole at the special place"],
gcD["R-13", "elementary", {"rde", "exceptional-order", "exp", "special-place"}, E^(-3 x) E^(1/(1 + E^x) + 2 x), "f = 2 + ..., order at E^x = 0"],
gcD["R-14", "elementary", {"rde", "exceptional-order", "exp", "ramified-special"}, Sqrt[1 + E^x] E^(-5 x/2) E^(E^x), "half-integral orders at E^x = 0"],
gcD["R-15", "elementary", {"rde", "exceptional-order", "exp", "special-place"}, E^(-3 x) E^(1/(1 + E^x) + x^2), "f = 2 x + ...: a logarithmic derivative over C(x)"],
gcD["R-16", "elementary", {"rde", "middle", "height2"}, (Log[x] + Sqrt[1 + Log[x]]) E^(x Sqrt[1 + Log[x]]), "corpus"],
gcD["R-17", "elementary", {"rde", "middle", "height2", "pole"}, E^(x Log[x])/(x + Sqrt[Log[x]])^2, "corpus"],
gcD["R-18", "elementary", {"rde", "middle", "compositum"}, E^(Sqrt[x] + Sqrt[1 + x])/(Sqrt[x] Sqrt[1 + x]), "corpus"],
gcD["R-19", "elementary", {"rde", "trace"}, Sqrt[1 + E^(x + Sqrt[x])] + x Log[x], "corpus"],
gcD["R-20", "elementary", {"rde", "special-residue", "base-alg"}, Log[1 + x E^Sqrt[1 + x^2]] + E^Sqrt[1 + x^2]/x, "corpus"],
gcD["R-21", "elementary", {"rde", "I"}, x E^(I x) Sqrt[1 + x], "constant field Q(I)"],
gcD["R-22", "elementary", {"rde", "constants"}, (x + 1)^3 E^(Sqrt[2] x) Sqrt[x], "constant field Q(Sqrt[2])"],
gcD["R-23", "elementary", {"rde", "torsion:3", "genus1", "exp", "base-alg"}, Log[(Sqrt[E^(3 Sqrt[x]) + x] - Sqrt[x])/(Sqrt[E^(3 Sqrt[x]) + x] + Sqrt[x])], "Y^2 = t^3 + x, t = E^Sqrt[x]"],
gcD["R-24", "elementary", {"rde", "exceptional-residue", "base-alg", "units"}, E^(x + 2 Log[x + Sqrt[1 + x^2]]) (x - Sqrt[1 + x^2])^2, "f = 1 + 2/Sqrt[1 + x^2]: orders at the two places over infinity"],
(* primitives: constants pinned by the orders 0 <= i < e (G4), and the trace (G5) *)
gcD["G4-1", "elementary", {"primitives", "log", "nested"}, Sqrt[Log[x] + Sqrt[Log[x]]]^7 + 3 Sqrt[Log[x] + Sqrt[Log[x]]]^3 + Log[x]^(3/2), "constants at the orders 0 <= i < 4"],
gcD["G4-2", "elementary", {"primitives", "log", "compositum"}, (Log[x] + x)^(7/2) - 5 x (Log[x] + x)^(5/2) + 7 (Log[x] + x)^(1/2) Log[x]^2, "corpus"],
gcD["G4-3", "elementary", {"primitives", "log", "ramified"}, Log[x]^(17/5) + Sqrt[2] Log[x]^(8/5) + x Log[x]^(2/5), "constants in Q(Sqrt[2])"],
gcD["G4-4", "elementary", {"primitives", "algebraic", "nested"}, Sqrt[x + Sqrt[x]]^7 + 2 Sqrt[x + Sqrt[x]]^3 - 5 Sqrt[x + Sqrt[x]], "the same with x as the monomial"],
gcD["G5-1", "elementary", {"trace", "log", "nested"}, Log[Log[x]] Log[x]^2 + Log[x + Sqrt[1 + Sqrt[Log[x]]]], "the trace part has logarithms of its own"],
gcD["G5-2", "elementary", {"trace", "exp", "compositum"}, x^2 Log[1 + E^x] + Sqrt[1 + E^x] Sqrt[x + E^x], "corpus"],
gcN["G5-3", "nonelementary", {"trace", "log", "nested"}, D[Log[x + Sqrt[1 + Sqrt[Log[x]]]], x] + Log[Log[x]], "[sum] with N-12: only the trace part is not elementary", "corpus"],
gcN["G5-4", "nonelementary", {"trace", "log", "nested"}, D[Log[Log[x]] Log[x]^2, x] + Sqrt[Log[x] + Sqrt[Log[x]]], "[sum] with N-8: only the traceless part is not elementary", "corpus"],
gcN["R-1b", "nearmiss", {"rde", "base-alg", "genus1"}, D[E^Sqrt[1 + x^3]/x^4, x] + E^Sqrt[1 + x^3], "[sum]: [R] v = a + b Y, Y = Sqrt[1 + x^3]: a' + 3 x^2 b/2 = 1, b' + 3 x^2 (a + b)/(2 (1 + x^3)) = 0; a pole of b of order m at a zero of 1 + x^3 needs m = 1/2, so a, b are polynomials; b = 0 gives a = 0, else deg a = deg b + 3 and the second equation has degree deg b + 2", "corpus"],
gcN["R-2b", "nearmiss", {"rde", "base-alg"}, D[E^x/(1 + x^3)^(5/2), x] + E^x/Sqrt[1 + x^3], "[sum]: [R] v = w/Sqrt[1 + x^3], w' + (1 - 3 x^2/(2 (1 + x^3))) w = 1: a pole of order m at a zero of 1 + x^3 needs -m - 1/2 = 0, so w is a polynomial, divisible by 1 + x^3 (no simple pole may be left), of degree d >= 3, and the left side has degree d", "corpus"],
gcN["R-5b", "nearmiss", {"rde", "base-alg", "nested"}, D[E^Sqrt[x + Sqrt[x]]/(x + Sqrt[x])^(3/2), x] + E^Sqrt[x + Sqrt[x]], "[sum] with N-9", "corpus"],
gcN["R-6b", "nearmiss", {"rde", "exceptional-residue"}, x^-6 E^(x + 5 Log[x]), "E^x/x", "corpus"],
gcN["R-12b", "nearmiss", {"rde", "exceptional-order", "exp"}, D[E^(-4 x) E^E^x (1 + x), x] + E^E^x, "[sum]: t = E^x: Int E^t/t dt", "corpus"],
gcN["R-25", "nonelementary", {"rde", "middle", "nested"}, E^Sqrt[1 + Sqrt[x]]/Sqrt[x]/Sqrt[1 + Sqrt[x]]^3, "s = Sqrt[1 + Sqrt[x]]: Int 4 E^s/s^2 ds", "corpus"],
gcE["R-26", "elementary", {"rde", "middle", "nested"}, E^Sqrt[1 + Sqrt[x]], None, "s = Sqrt[1 + Sqrt[x]], x = (s^2 - 1)^2: Int 4 s (s^2 - 1) E^s ds", "corpus"],

(* ======= 7. exceptional orders and residue fields, found by reading G8 ==== *)
gcD["R-30", "elementary", {"rde", "exceptional-order", "log", "ramified"}, Log[x]^(7/2) E^(1/Log[x] - 7/2 Log[Log[x]]), "v = t^(7/2) has order -7 at t = Infinity, g allows only -5"],
gcD["R-31", "elementary", {"rde", "exceptional-order", "log", "ramified"}, (Log[x]^(7/2) + x) E^(1/Log[x] - 7/2 Log[Log[x]]) + Log[x]^(1/2), "as R-30 with a second term"],
gcD["R-32", "elementary", {"rde", "exceptional-order", "base-alg"}, (x^(7/2) + Sqrt[x]) E^(1/x - 7/2 Log[x]), "the same at x = Infinity"],
gcD["R-33", "elementary", {"rde", "exceptional-residue", "log", "ramified"}, (x + Log[x])^(-7/2) E^((x + Log[x])^5 + 7/2 Log[x + Log[x]]), "g has no pole at x + Log[x] = 0, v one of order 7 in the uniformiser"],
gcD["R-34", "elementary", {"rde", "exceptional-residue", "base-alg", "genus1"}, (1 + x^3)^(-5/2) E^((1 + x^3)^3 + 5/2 Log[1 + x^3]) + Sqrt[1 + x^3], "the same on Y^2 = x^3 + 1"],
gcD["R-35", "elementary", {"rde", "exceptional-residue", "base-alg", "unramified"}, (Sqrt[1 + x] - 2)^-4 E^((Sqrt[1 + x] - 2)^5 + 4 Log[Sqrt[1 + x] - 2]), "exceptional at one of the two places over x = 3"],
gcD["R-36", "elementary", {"rde", "exceptional-order", "exp"}, E^(3 x) Sqrt[1 + E^x] E^(E^(-x)) + E^(E^(-x) - 3 x) Sqrt[1 + E^x], "orders +-3 at both special places"],
gcD["R-37", "elementary", {"rde", "residue-field-place", "base-alg"}, Sqrt[1 + 2 x^2] E^(x + Sqrt[1 + 2 x^2]), "places over x = Infinity with the residue field Q(Sqrt[2])"],
gcD["G-pf1", "elementary", {"residue-field-place", "log"}, x Sqrt[2 Log[x]^2 + x] + Log[Log[x] + Sqrt[2 Log[x]^2 + x]], "residue field k(Sqrt[2]) at infinity"],
gcD["G-pf2", "elementary", {"residue-field-place", "log"}, Log[x] Sqrt[x Log[x]^2 + 1] + Log[x + Sqrt[x Log[x]^2 + 1]], "residue field k(Sqrt[x]) at infinity"],
gcD["G-pf3", "elementary", {"residue-field-place", "exp"}, x Sqrt[x E^(2 x) + 1] + Log[1 + Sqrt[x E^(2 x) + 1]], "residue field k(Sqrt[x]) at E^x = Infinity: Risch equations over Q(Sqrt[x])(x)"],
gcD["G-pf4", "elementary", {"residue-field-place", "exp"}, E^(-x) Sqrt[E^x + x^2 + 1] + Log[E^x + Sqrt[E^x + x^2 + 1]], "residue field k(Sqrt[1 + x^2]) at E^x = 0"],
gcD["G-pf5", "elementary", {"residue-field-place", "log", "nested"}, Sqrt[Log[x] + Sqrt[x Log[x]^2 + 1]], "nested, residue field of degree 4 over k"],
gcD["G-pf6", "elementary", {"residue-field-place", "log", "cubic"}, (2 Log[x]^3 + x)^(1/3) Log[x], "residue field k(2^(1/3))"],
gcN["G-pf7", "nonelementary", {"residue-field-place", "log"}, 1/Sqrt[x Log[x]^2 + 1], "the coefficient of 1/t at infinity is x^(-1/2); a residue would need x^(-1/2) + c/x in D(Q(x, Sqrt[x])): c = 0 and v_1 = 2 Sqrt[x]; then f = D v, v regular at the normal places and at infinity, v in k: impossible", "corpus"],
(* the tower construction *)
gcD["T-1", "edge", {"tower", "exp", "base-alg"}, E^Sqrt[1 + 1/x], "Together rewrites the radicand inside the exponent"],
gcN["T-2", "edge", {"tower", "exp", "base-alg"}, E^Sqrt[1 + 1/x], "s = Sqrt[1 + 1/x], x = 1/(s^2 - 1): by parts x E^s - Int E^s/(s^2 - 1) ds, [R]", "corpus"],
gcD["T-3", "edge", {"tower", "exp", "log"}, E^(x Sqrt[1 + Log[x]/x]), "as T-1"],
gcD["T-4", "edge", {"tower", "sample-point"}, Sqrt[x - 37/17] Log[x], "the radicand vanishes at the sample point"],
gcD["T-5", "edge", {"tower", "sample-point"}, Sqrt[1 + Log[x - 37/17]] + x, "a logarithm singular at the sample point"],
gcD["T-6", "edge", {"tower", "sample-point"}, Sqrt[Log[17 x/37]] + Sqrt[Log[17 x/37] + x - 37/17], "logarithm and radicands vanish at the sample point"],
gcD["T-7", "edge", {"tower", "sample-point", "reducible"}, Sqrt[x^2 - 74/17 x + 1369/289] Log[x], "a square whose root vanishes at the sample point: the branch is ambiguous there"],
gcD["T-8", "edge", {"tower", "sample-point", "exp"}, Sqrt[1 + E^E^(x^3)], "a value of 10^(10^4) at the sample point"],
gcD["T-9", "edge", {"dependent", "constants", "log"}, Sqrt[Log[2 x] + 1] Log[x], "Log[2 x] and Log[x] together"],
gcD["T-10", "edge", {"dependent", "log"}, Sqrt[1 + Log[-x]] Log[x], "Log[-x] - Log[x] = +-I Pi"],
gcD["T-11", "edge", {"dependent", "log", "I"}, Log[x + I] Log[x - I] Sqrt[Log[x^2 + 1]], "Log[x^2 + 1] = Log[x + I] + Log[x - I]"],
gcD["D-1", "edge", {"dependent", "log", "base-alg", "units"}, Log[Sqrt[x + 1] + Sqrt[x]] Log[2 x + 1 + 2 Sqrt[x^2 + x]] + x, "the second logarithm is twice the first"],
gcD["D-2", "edge", {"dependent", "exp", "base-alg"}, E^(Sqrt[x + 1] + Sqrt[x]) + x E^(1/(Sqrt[x + 1] - Sqrt[x])), "equal exponents written differently"],
gcD["D-3", "edge", {"dependent", "log", "height2"}, Sqrt[1 + Log[Log[x]]] Log[Log[x]^2 + Log[x]] + Log[1 + Log[x]], "Log[t^2 + t] = Log[t] + Log[1 + t], t = Log[x]"],
gcD["D-4", "edge", {"dependent", "log", "exp"}, Sqrt[Log[1 + E^x]] Log[1 + E^(-x)], "Log[1 + E^(-x)] = Log[1 + E^x] - x"],
gcD["D-5", "edge", {"dependent", "log", "exp"}, Sqrt[Log[(1 + x) E^x]] Log[1 + x], "Log[(1 + x) E^x] = x + Log[1 + x]"],
gcD["D-6", "edge", {"dependent", "exp", "algebraic"}, Sqrt[1 + x] E^(x + Log[1 + x]/2) + E^(2 x), "E^(x + Log[1 + x]/2) = Sqrt[1 + x] E^x: algebraic over the field of E^x"],
gcD["D-7", "edge", {"dependent", "exp", "constants"}, Sqrt[E^(Sqrt[2] x) + 1] + E^((1 + Sqrt[2]) x) E^x, "E^((1 + Sqrt[2]) x), E^(Sqrt[2] x), E^x"],
gcD["D-8", "edge", {"dependent", "log", "nested"}, Log[1 + Sqrt[Log[x]]] Log[1 - Sqrt[Log[x]]] + Log[1 - Log[x]]^2, "Log[1 - t] = Log[1 + s] + Log[1 - s], s = Sqrt[t]"],
gcN["D-9", "nonelementary", {"dependent", "log", "nested", "dilog"}, Log[1 + Sqrt[Log[x]]]/(x (1 - Sqrt[Log[x]])) + Log[1 - Log[x]]/x, "s = Sqrt[Log[x]]: Int 2 s Log[1 + s]/(1 - s) ds + elementary = elementary + 2 Int Log[1 + s]/(1 - s) ds, [Li2]", "corpus"],
(* constants with hidden relations: each constant factor k is zero, so f is the
   derivative of an elementary function; an engine that takes the constants for
   independent certifies the E^(x^2) term.  No verdict is acceptable, a
   certificate is false                                                        *)
gcE["H-1", "edge", {"hidden-constant", "transcendental-constant"}, 1/x + (Cos[1]^2 + Sin[1]^2 - 1) E^(x^2), Log[x], "Cos^2 + Sin^2 = 1", "corpus"],
gcE["H-2", "edge", {"hidden-constant", "transcendental-constant"}, 1/x + (Log[6] - Log[2] - Log[3]) E^(x^2), Log[x], "Log[6] = Log[2] + Log[3]", "corpus"],
gcE["H-3", "edge", {"hidden-constant", "algebraic-constant"}, 1/x + (Sqrt[6] - Sqrt[2] Sqrt[3]) E^(x^2), Log[x], "Sqrt[6] = Sqrt[2] Sqrt[3]", "corpus"],
gcE["H-4", "edge", {"hidden-constant", "algebraic-constant"}, 1/x + (GoldenRatio^2 - GoldenRatio - 1) E^(x^2), Log[x], "the golden ratio", "corpus"],
gcE["H-5", "edge", {"hidden-constant", "transcendental-constant"}, 1/x + (Cosh[1]^2 - Sinh[1]^2 - 1) E^(x^2), Log[x], "hyperbolic", "corpus"],
gcE["H-6", "edge", {"hidden-constant", "transcendental-constant"}, 1/x + (4 ArcTan[1/5] - ArcTan[1/239] - Pi/4) E^(x^2), Log[x], "Machin", "classical"],
gcE["H-7", "edge", {"hidden-constant", "transcendental-constant"}, 1/x + (Sin[2] - 2 Sin[1] Cos[1]) E^x/x, Log[x], "double angle", "corpus"],
gcE["H-8", "edge", {"hidden-constant", "algebraic-constant"}, 1/x + ((2 + Sqrt[5])^(1/3) - (Sqrt[5] - 2)^(1/3) - 1) E^(x^2), Log[x], "the real root 1 of y^3 + 3 y - 4", "classical"],
gcE["H-9", "edge", {"hidden-constant", "algebraic-constant"}, 1/x + ((-1)^(2/3) - (-1)^(1/3) + 1) E^(x^2), Log[x], "a root of z^2 - z + 1", "corpus"],
gcE["H-10", "edge", {"hidden-constant", "algebraic-constant"}, 1/x + (Cos[Pi/7] - Cos[2 Pi/7] + Cos[3 Pi/7] - 1/2) E^(x^2), Log[x], "cosines of Pi/7", "classical"],
gcE["H-11", "edge", {"hidden-constant", "transcendental-constant", "exponent"}, E^((Log[6] - Log[2] - Log[3]) x)/x, Log[x], "the exponent is zero", "corpus"],
gcE["H-12", "edge", {"hidden-constant", "transcendental-constant", "exponent"}, E^((Cos[1]^2 + Sin[1]^2) x^2) - E^(x^2) + x, x^2/2, "equal exponentials", "corpus"],
gcD["H-13", "edge", {"hidden-constant", "algebraic-constant", "exponent"}, Sqrt[1 + E^((Sqrt[2] + Sqrt[3]) x)] + E^(Sqrt[5 + 2 Sqrt[6]] x), "Sqrt[5 + 2 Sqrt[6]] = Sqrt[2] + Sqrt[3]"],
gcE["H-14", "edge", {"hidden-constant", "transcendental-constant", "residue"}, 1/(x Sqrt[1 + Log[x]]) + (E^(2 Log[3]/Log[9]) - E)/Log[x], 2 Sqrt[1 + Log[x]], "Log[9] = 2 Log[3]", "corpus"],
gcE["H-15", "edge", {"hidden-constant", "transcendental-constant"}, 1/x + (Gamma[1/2]^2 - Pi) E^(x^2), Log[x], "Gamma[1/2]^2 = Pi", "classical"],
gcE["H-16", "edge", {"hidden-constant", "transcendental-constant"}, 1/x + (ArcSin[3/5] + ArcSin[4/5] - Pi/2) E^(x^2), Log[x], "complementary angles", "corpus"],
gcE["H-17", "edge", {"hidden-constant", "transcendental-constant", "nested"}, D[Sqrt[1 + Sqrt[Log[x]]], x] + (Log[1 + Sqrt[2]] + Log[Sqrt[2] - 1]) Sqrt[Log[x]], Sqrt[1 + Sqrt[Log[x]]], "(1 + Sqrt[2]) (Sqrt[2] - 1) = 1", "corpus"],
gcE["H-18", "edge", {"hidden-constant", "algebraic-constant", "nested"}, D[Sqrt[1 + Sqrt[Log[x]]], x] + (Sqrt[3 + 2 Sqrt[2]] - 1 - Sqrt[2]) Sqrt[Log[x]], Sqrt[1 + Sqrt[Log[x]]], "Sqrt[3 + 2 Sqrt[2]] = 1 + Sqrt[2]", "corpus"],
(* functions of x outside the class, with relations or elementary integrals *)
gcE["H-19", "edge", {"hidden-function"}, 1/x + (Cos[x]^2 + Sin[x]^2 - 1) E^(x^2), Log[x], "trigonometric identity in x", "corpus"],
gcD["H-20", "edge", {"hidden-function"}, ArcTan[x] Log[x] + Sqrt[Log[x] + 1], "ArcTan beside a logarithm"],
gcD["H-21", "edge", {"hidden-function"}, ArcSin[x] Sqrt[Log[x] + 1], "ArcSin beside a logarithm"],
gcD["H-22", "edge", {"hidden-function"}, Cosh[x] Sqrt[1 + E^x], "Cosh beside E^x"],
gcD["H-23", "edge", {"hidden-function"}, gg[x] Log[x], "an undefined function"],
(* general powers *)
gcD["P-1", "elementary", {"general-power", "exp-of-logs", "height4"}, x^x (1 + x)^x, "two exponentials E^(x Log[x]), E^(x Log[1 + x]): one Risch equation over the other"],
gcD["P-2", "elementary", {"general-power", "exp-of-logs"}, x^x/(x + Log[x]), "a pole at a normal prime"],
gcD["P-3", "elementary", {"general-power", "exp-of-logs"}, x^x (1 + x)^x Log[x] + x^(x^2), "three general powers"],
gcD["P-4", "elementary", {"general-power", "exp-of-logs", "constants"}, (1 + x)^Sqrt[2] x^Sqrt[3] Sqrt[x + 2], "two irrational powers"],
gcD["P-5", "elementary", {"general-power", "exp-of-logs"}, (x^x + E^(x^2)) Sqrt[Log[x]], "corpus"],
gcD["P-7", "elementary", {"general-power", "exp-of-logs"}, x^x Log[x]^x, "corpus"],
gcD["P-8", "elementary", {"general-power", "exp-of-logs"}, E^(x Log[x] + x) (1 + x)^x, "E^(x Log[x] + x) comes back from the evaluator as E^x x^x"],
gcD["P-9", "elementary", {"general-power", "exp-of-logs"}, x^x (1 + x)^Sqrt[2], "corpus"],
gcN["P-6", "nearmiss", {"general-power", "exp-of-logs"}, D[x^x (1 + x)^x, x] + x^x, "[sum] with N-10", "corpus"],

(* ============================================================ 5. edges ==== *)
gcE["X-0", "edge", {"trivial"}, 0, 0, "zero", "corpus"],
gcE["X-c", "edge", {"trivial", "constants"}, Sqrt[2] + 1, (Sqrt[2] + 1) x, "constant", "corpus"],
gcE["X-cI", "edge", {"trivial", "I"}, 3 + 2 I, (3 + 2 I) x, "constant", "corpus"],
gcE["X-z1", "edge", {"zero", "log"}, Log[x^2] - 2 Log[x], 0, "zero for x > 0, a constant elsewhere", "corpus"],
gcE["X-z2", "edge", {"zero", "constants"}, x (Sqrt[5 + 2 Sqrt[6]] - Sqrt[2] - Sqrt[3]), 0, "Sqrt[5 + 2 Sqrt[6]] = Sqrt[2] + Sqrt[3]", "corpus"],
gcE["X-z3", "edge", {"zero", "nested", "log"}, Sqrt[1 + Log[x] + 2 Sqrt[Log[x]]] - 1 - Sqrt[Log[x]], 0, "a perfect square", "corpus"],
gcE["X-z4", "edge", {"zero", "denesting"}, Log[x] (Sqrt[2 x + 1 + 2 Sqrt[x^2 + x]] - Sqrt[x] - Sqrt[x + 1]), 0, "denesting", "corpus"],
gcD["X-d1", "edge", {"dependent", "log"}, Log[x]^2 Log[x^3] + Sqrt[Log[x^2] + x], "Log[x^2], Log[x^3] dependent on Log[x]"],
gcD["X-d2", "edge", {"dependent", "exp"}, Sqrt[E^x + E^(2 x) + E^(x/2)], "E^x, E^(2x), E^(x/2)"],
gcD["X-d3", "edge", {"dependent", "algebraic"}, Sqrt[x + x^(1/4)] + x^(3/4), "Sqrt[x], x^(1/4)"],
gcD["X-d4", "edge", {"dependent", "log"}, Sqrt[Log[x] + 1] Log[x^2 + x] + Log[1 + x], "Log[x^2 + x] = Log[x] + Log[1 + x]"],
gcD["X-d5", "edge", {"dependent", "exp", "log"}, Sqrt[1 + E^(x + Log[x])] + E^(2 Log[x]), "E^(x + Log[x]) = x E^x"],
gcD["X-d6", "edge", {"dependent", "log", "base-alg"}, Log[Sqrt[x]] Sqrt[Log[x]] + Log[x + Sqrt[x]], "Log[x + Sqrt[x]] = Log[x]/2 + Log[1 + Sqrt[x]]"],
gcD["X-d7", "edge", {"dependent", "log", "base-alg"}, Log[x + Sqrt[x^2 - 1]] Log[x - Sqrt[x^2 - 1]], "the two logarithms are opposite"],
gcD["X-d8", "edge", {"dependent", "constants", "log"}, Sqrt[Log[2 x] + 1] + Log[x], "Log[2 x] - Log[x] = Log[2]"],
gcD["X-d9", "edge", {"dependent", "constants", "exp"}, Sqrt[E^(x + 1) + E^x], "E^(x + 1) = E E^x"],
gcD["X-r1", "edge", {"reducible", "log"}, Sqrt[Log[x]] Sqrt[1 + Log[x]] Sqrt[Log[x]^2 + Log[x]], "the product of the radicals is rational"],
gcD["X-r2", "edge", {"reducible", "nested"}, Sqrt[Log[x] + 2 Sqrt[Log[x] - 1]], "denests to 1 + Sqrt[Log[x] - 1]"],
gcD["X-r3", "edge", {"reducible"}, (x^2 + 2 x Log[x] + Log[x]^2)^(1/4), "a square under a fourth root"],
gcD["X-r4", "edge", {"reducible", "exp"}, Sqrt[E^(2 x) + 2 x E^x + x^2] + Sqrt[E^x], "a perfect square"],
gcD["X-k1", "edge", {"constant-field", "log"}, Sqrt[Log[x]] + x Sqrt[2 Log[x]], "Sqrt[2] in the field"],
gcD["X-k2", "edge", {"constant-field", "exp"}, Sqrt[1 + E^x] + x Sqrt[3 + 3 E^x], "Sqrt[3] in the field"],
gcD["X-k3", "edge", {"constant-field", "log"}, Log[x + (Log[x])^(1/3)] + (2 Log[x])^(1/3), "2^(1/3) in the field"],
gcD["X-k4", "edge", {"constant-field", "base-alg", "log"}, Sqrt[x Log[x]] + Log[x] Sqrt[Log[x]], "Sqrt[x] is algebraic over k in the field"],
gcD["X-k5", "edge", {"constant-field", "exp", "base-alg"}, Sqrt[x + x E^x] + Sqrt[1 + E^x], "Sqrt[x] in the field over E^x"],
gcD["X-k6", "edge", {"constant-field", "nested", "log"}, Sqrt[Log[x]^2 + Sqrt[2] Log[x] + 1], "Sqrt[2] in the coefficients"],
gcD["X-k7", "edge", {"constant-field", "I", "log"}, Sqrt[Log[x]] + Sqrt[-Log[x]], "I in the field"],
gcD["X-i1", "edge", {"I", "log"}, Log[Log[x] + I Sqrt[1 + Log[x]]], "corpus"],
gcD["X-i2", "edge", {"I", "exp"}, Sqrt[1 + E^(I x)], "corpus"],
gcD["X-i3", "edge", {"I", "log"}, Sqrt[Log[x + I] + Log[x - I]], "corpus"],
gcD["X-i4", "edge", {"I", "exp", "compositum"}, Sqrt[x + E^(I x)] + E^x, "corpus"],
gcD["X-a1", "edge", {"constants", "log"}, 2^(1/3) Sqrt[Log[x] + Sqrt[2]], "algebraic numbers of degree 6"],
gcD["X-a2", "edge", {"constants", "exp"}, Sqrt[E^x + (-1)^(1/3)], "a root of unity"],
gcD["X-a3", "edge", {"constants", "exp"}, Sqrt[E^(Sqrt[2] x) + E^x], "independent exponentials with an algebraic ratio"],
gcD["X-b1", "edge", {"branch"}, x Sqrt[x^2] , "Sqrt[x^2] = +-x"],
gcD["X-b2", "edge", {"branch", "log"}, Sqrt[(Log[x] - 2)^2] Log[x], "changes branch at x = E^2"],
gcD["X-b3", "edge", {"branch"}, Sqrt[x] Sqrt[x - 5] + Sqrt[x^2 - 5 x], "2 Sqrt[x^2 - 5 x] or 0"],
gcD["X-b4", "edge", {"branch", "log"}, Sqrt[1/Log[x]] Sqrt[Log[x]] x + Log[x], "Sqrt[1/t] Sqrt[t] = +-1"],
gcU["X-b5", "edge", {"branch", "exp"}, (1 + Sqrt[x^2]/x) E^(x^2), "2 E^(x^2) for x > 0, 0 for x < 0", "corpus"],
gcD["X-al1", "edge", {"algebraic"}, Sqrt[x + Sqrt[x + 1]], "purely algebraic, nested"],
gcD["X-al2", "edge", {"algebraic", "logpart"}, Log[x + Sqrt[x + Sqrt[x + 1]]], "purely algebraic, nested"],
gcE["X-al3", "edge", {"algebraic", "nested", "genus0"}, 1/Sqrt[1 + Sqrt[1 + x]], None, "genus 0", "corpus"],
gcE["X-al4", "edge", {"algebraic", "compositum", "genus0"}, 1/(Sqrt[x] + Sqrt[x + 1] + 1), None, "genus 0", "corpus"],
gcE["X-al5", "edge", {"algebraic", "torsion:7", "genus1"}, (5 x - 28)/(x Sqrt[16 + 8 x - 15 x^2 + 4 x^3]), gcTateLog["7", x], "checked by differentiation", "Kubert, X_1(7)"],
gcE["X-al6", "edge", {"algebraic", "torsion:12", "genus1"}, 2 (31 x - 1260)/(x Sqrt[44100 - 18060 x + 1009 x^2 + 4 x^3]), gcTateLog["12", x], "checked by differentiation", "Kubert, X_1(12)"],
gcE["X-al7", "edge", {"algebraic", "compositum", "genus1"}, (Sqrt[x] + Sqrt[x + 1])/Sqrt[x + 2], None, "a sum of integrals over conics", "corpus"],
gcN["X-al8", "edge", {"algebraic", "genus1", "torsion:infinite"}, 1/((x - 3) Sqrt[x^3 - 2]), "[T], as L-i1", "corpus"],
gcE["X-al9", "edge", {"algebraic", "nested", "chebyshev", "pair:X-al9"}, (1 + Sqrt[x])^(1/3) x^(1/3), None, "s = Sqrt[x]: Int 2 s^(5/3) (1 + s)^(1/3) ds, [C]: 8/3 + 1/3 = 3", "corpus"],
gcN["X-al9b", "edge", {"algebraic", "nested", "chebyshev", "pair:X-al9"}, (1 + Sqrt[x])^(1/3) x^(1/4), "s = Sqrt[x]: Int 2 s^(3/2) (1 + s)^(1/3) ds, [C]: 5/2 + 1/3 is no integer", "corpus"],
gcE["X-tr1", "edge", {"transcendental"}, D[Log[x]^3/(x + E^x) + Log[Log[x] + E^x], x], Log[x]^3/(x + E^x) + Log[Log[x] + E^x], "derivative", "corpus"],
gcN["X-tr2", "edge", {"transcendental"}, D[Log[x]^3/(x + E^x) + Log[Log[x] + E^x], x] + E^x/x, "[sum]", "corpus"],
gcE["X-tr3", "edge", {"transcendental", "big"}, D[(Log[x]^5 + 3 x)/(E^x + 1)^4, x], (Log[x]^5 + 3 x)/(E^x + 1)^4, "derivative", "corpus"],
gcD["V-1", "elementary", {"general-power", "irrational-log"}, (1 + x) x^Sqrt[2] E^((1 - (Sqrt[2] Log[x] + Log[1 + x]) x^Sqrt[2])/x^Sqrt[2]), "false certificate of v0.7645 (irrational multiple of a logarithm in the exponent)"],
gcE["V-2", "elementary", {"general-power", "parameter"}, D[(1 + x) x^aa E^((1 - (aa Log[x] + Log[1 + x]) x^aa)/x^aa), x] - Sqrt[1 + x]/x^2, None, "derivative plus an algebraic function of genus 0", "false certificate of v0.7645"],
gcE["V-3", "edge", {"parameter", "branch"}, (Log[aa^2 x^2] - 2 Log[aa x] + 2 Pi I) E^(x^2), None, "0 for aa < 0 < x: no certificate may be given", "false certificate of v0.7645"],
gcE["V-4", "edge", {"parameter", "branch"}, (Sqrt[x (1 + Log[x])^2] + (1 + Log[x]) Sqrt[aa x] Sqrt[1/aa]) E^(x^2), None, "0 for aa < 0, x > 1/E: no certificate may be given", "false certificate of v0.7650"],
gcE["V-5", "edge", {"parameter", "branch"}, (Sqrt[(1 + x) (1 + Log[x])^2] + (1 + Log[x]) Sqrt[aa^2 + aa^2 x]/aa) E^(x^2), None, "0 for aa < 0, x > 1/E: no certificate may be given", "false certificate of v0.7650"],
gcE["V-6", "edge", {"parameter", "branch"}, (E^((2 x + Log[x])/2) + E^x Sqrt[aa x] Sqrt[1/aa]) E^(x^2), None, "0 for aa < 0 < x: no certificate may be given", "false certificate of v0.7650"],
gcE["V-7", "edge", {"parameter", "branch"}, (aa E^x + Sqrt[aa^2 E^(2 x)]) E^(x^2), None, "0 for aa < 0, x real: no certificate may be given", "false certificate of v0.7650 (single-radical route)"],
gcD["V-8", "elementary", {"general-power", "parameter"}, E^(x^aa), "internal error of v0.7650"],
gcD["X-p1", "edge", {"parameter"}, Sqrt[aa + Sqrt[Log[x]]], "a symbolic parameter (known gap)"],
gcD["X-p2", "edge", {"constants", "transcendental-constant"}, Sqrt[Pi + Sqrt[Log[x]]], "Pi (known gap)"],
gcD["X-p3", "edge", {"constants", "transcendental-constant"}, Sqrt[Log[2] + Sqrt[Log[x]]], "Log[2] (known gap)"],
gcD["X-big", "edge", {"coefficients"}, Sqrt[123456789012345 Log[x] + 987654321/1234567 Sqrt[Log[x]] + 31415926535], "large coefficients"]
};
