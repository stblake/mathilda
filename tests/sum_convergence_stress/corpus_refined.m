(* tests/sum_convergence_stress/corpus_refined.m

   Stress records for the refined named tests of SumConvergence:
   {"BertrandTest", "Depth" -> k}, {"KummerTest", "Sequence" -> b},
   {"CondensationTest", "Sequence" -> u} and "ErmakoffTest".
   Record format and grading: prelude.m.

   Notation in the derivations: q = a_n/a_(n+1) (inverse ratio),
   L = Log[n], L2 = Log[Log[n]], L3 = Log[L2], L4 = Log[L3].
   Bertrand: B_0 = n (q - 1) (Raabe), B_k = L_k (B_(k-1) - 1).  On the
   log scale a_n = 1/(n L ... L_(k-1) L_k^p) gives B_k -> p, and any term
   that stops at a shallower level gives B_k -> 0 (B_(k-1) - 1 = O(1/n)
   times logs).  Kummer: rho = lim (b_n q - b_(n+1)); with b' the
   derivative, rho ~ b (q - 1) - b', so b = n gives B_0 - 1, b = n L gives
   B_1 - 1, b = n L L2 gives B_2 - 1; b = 1/a_n gives rho = 0 exactly.
   Ermakoff: L_E = lim E^x f(E^x)/f(x).  For f in a Hardy field built
   from finitely many iterated logs/exps, L_E is 0 or Infinity (one
   E^x-substitution moves the term one log level up), so an L_E = 1
   record cannot be written in closed form and none is included.
   Truths are the classical facts: p-series, Bertrand/Abel log scale
   (Sum 1/(n L ... L_(k-1) L_k^p) converges iff p > 1, by the integral
   test), Gauss for hypergeometric terms (q = 1 + h/n + O(1/n^2):
   converges iff h > 1), Stirling, comparison, Leibniz, Cauchy and
   Schlomilch condensation.  None was read off Mathilda. *)
{
(* ===================== BertrandTest ===================== *)
(* 1/(n L), depth 1: B_0 = 1 + 1/L + O(1/(n L)), B_1 = 1 + O(1/n) -> 1: inconclusive everywhere => unevaluated.  Truth: integral of 1/(x log x) = log log x diverges. *)
{"bertrand-01", "BertrandTest", Hold[1/(n Log[n])], n, {}, False, False, {}},
(* same with explicit Depth -> 1: B_1 -> 1, inconclusive.  Divergent (Abel). *)
{"bertrand-02", {"BertrandTest", "Depth" -> 1}, Hold[1/(n Log[n])], n, {}, False, False, {}},
(* 1/(n L), depth 2: B_1 = 1 + O(1/n), B_2 = L2 O(1/n) -> 0 < 1: conclusive divergence. *)
{"bertrand-03", {"BertrandTest", "Depth" -> 2}, Hold[1/(n Log[n])], n, {}, False, True, {}},
(* 1/(n L L2), depth 2: B_2 -> 1 (threshold of level 2): inconclusive => unevaluated.  Divergent: integral = log log log x. *)
{"bertrand-04", {"BertrandTest", "Depth" -> 2}, Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, False, {}},
(* 1/(n L L2), depth 1: B_1 = 1 + 1/L2 + ... -> 1: inconclusive.  Divergent. *)
{"bertrand-05", "BertrandTest", Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, False, {}},
(* 1/(n L L2), depth 3: B_2 - 1 = O(1/n) times logs, so B_3 = L3 (B_2 - 1) -> 0 < 1: conclusive divergence. *)
{"bertrand-06", {"BertrandTest", "Depth" -> 3}, Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, True, {}},
(* 1/(n L L2^2), depth 1: B_1 = 1 + 2/L2 + ... -> 1: inconclusive => unevaluated, although the series converges (integral = -1/log log x). *)
{"bertrand-07", "BertrandTest", Hold[1/(n Log[n] Log[Log[n]]^2)], n, {}, True, False, {}},
(* 1/(n L L2^2), depth 2: B_2 -> 2 > 1: converges. *)
{"bertrand-08", {"BertrandTest", "Depth" -> 2}, Hold[1/(n Log[n] Log[Log[n]]^2)], n, {}, True, True, {}},
(* 1/(n L L2 L3), depth 3: B_3 -> 1, threshold: inconclusive.  Divergent (integral log L3). *)
{"bertrand-09", {"BertrandTest", "Depth" -> 3}, Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]])], n, {}, False, False, {}},
(* 1/(n L L2 L3^2), depth 3: B_3 -> 2 > 1: converges. *)
{"bertrand-10", {"BertrandTest", "Depth" -> 3}, Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]]^2)], n, {}, True, True, {}},
(* 1/(n L L2 L3^2), depth 2: B_2 -> 1: inconclusive => unevaluated; convergent. *)
{"bertrand-11", {"BertrandTest", "Depth" -> 2}, Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]]^2)], n, {}, True, False, {}},
(* 1/(n L L2 L3), depth 4: B_4 -> 0 < 1: conclusive divergence. *)
{"bertrand-12", {"BertrandTest", "Depth" -> 4}, Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]])], n, {}, False, True, {}},
(* 1/(n L L2 L3 L4), depth 4: B_4 -> 1: inconclusive.  Divergent (integral log L4; L4 > 0 for n > E^E^E). *)
{"bertrand-13", {"BertrandTest", "Depth" -> 4}, Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]] Log[Log[Log[Log[n]]]])], n, {}, False, False, {}},
(* 1/(n L L2 L3 L4^2), depth 4: B_4 -> 2: converges (integral -1/L4). *)
{"bertrand-14", {"BertrandTest", "Depth" -> 4}, Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]] Log[Log[Log[Log[n]]]]^2)], n, {}, True, True, {}},
(* 1/(n L^p), p real, depth 1: B_0 = 1 + p/L + O(1/n), B_1 -> p: conclusive for p != 1, inconclusive at p = 1 (completed: divergent).  Truth p > 1. *)
{"bertrand-15", "BertrandTest", Hold[1/(n Log[n]^p)], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}, {p -> 0}}},
(* 1/(n L L2^p), depth 2: B_2 -> p, conclusive off p = 1.  Truth p > 1 (integral of du/u^p, u = L2). *)
{"bertrand-16", {"BertrandTest", "Depth" -> 2}, Hold[1/(n Log[n] Log[Log[n]]^p)], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/(n L L2^p), depth 1: B_1 = 1 + p/L2 + ... -> 1 for EVERY p: conclusive nowhere => unevaluated.  Truth p > 1. *)
{"bertrand-17", "BertrandTest", Hold[1/(n Log[n] Log[Log[n]]^p)], n, {Assumptions -> Element[p, Reals]}, p > 1, False, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/(n L L2 L3^p), depth 3: B_3 -> p.  Truth p > 1. *)
{"bertrand-18", {"BertrandTest", "Depth" -> 3}, Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]]^p)], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 5/4}}},
(* L^q/n^p, p, q real, depth 1: B_0 -> p; p != 1 gives B_1 -> sign(p - 1) Infinity; p = 1 gives B_1 -> -q, conclusive for q != -1.  Truth p > 1 or (p = 1, q < -1) (log scale). *)
{"bertrand-19", "BertrandTest", Hold[Log[n]^q/n^p], n, {Assumptions -> Element[p, Reals] && Element[q, Reals]}, p > 1 || (p == 1 && q < -1), True, {{p -> 2, q -> 3}, {p -> 1, q -> -2}, {p -> 1, q -> -1}, {p -> 1, q -> 0}, {p -> 1/2, q -> -5}}},
(* 1/(n^p L^q), depth 2: p != 1: B_2 -> +-Infinity; p = 1: B_1 -> q, q != 1 gives B_2 -> +-Infinity, q = 1 gives B_2 -> 0 (diverges).  Conclusive everywhere.  Truth p > 1 or (p = 1, q > 1). *)
{"bertrand-20", {"BertrandTest", "Depth" -> 2}, Hold[1/(n^p Log[n]^q)], n, {Assumptions -> Element[p, Reals] && Element[q, Reals]}, p > 1 || (p == 1 && q > 1), True, {{p -> 2, q -> -3}, {p -> 1, q -> 2}, {p -> 1, q -> 1}, {p -> 1, q -> 0}, {p -> 1/2, q -> 5}}},
(* 1/n^p, depth 1: B_0 -> p; at p = 1 B_0 = 1 exactly, B_1 = 0 < 1: diverges.  Conclusive everywhere.  Truth p > 1. *)
{"bertrand-21", "BertrandTest", Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 0}, {p -> 1}, {p -> 2}, {p -> 1/2}, {p -> -1}}},
(* Pochhammer[a,n]/Pochhammer[b,n], a, b > 0: q = (n + b)/(n + a), h = b - a (Gauss); hypergeometric so B_1 -> sign(h - 1) Infinity, or 0 at h = 1 (diverges): conclusive everywhere.  Term ~ Gamma(b)/Gamma(a) n^(a - b).  Truth b > a + 1. *)
{"bertrand-22", "BertrandTest", Hold[Pochhammer[a, n]/Pochhammer[b, n]], n, {Assumptions -> a > 0 && b > 0}, b > a + 1, True, {{a -> 1, b -> 3}, {a -> 1, b -> 2}, {a -> 1/2, b -> 2}, {a -> 2, b -> 2}, {a -> 1, b -> 5/2}}},
(* Binomial[2n,n]^2/16^n: q = ((2n + 2)/(2n + 1))^2, B_0 - 1 = -(n + 1)/(2n + 1)^2 ~ -1/(4n), B_1 -> 0 < 1: diverges.  Term ~ 1/(Pi n). *)
{"bertrand-23", "BertrandTest", Hold[Binomial[2 n, n]^2/16^n], n, {}, False, True, {}},
(* Binomial[2n,n]^3/64^n ~ (Pi n)^(-3/2): h = 3/2, B_0 -> 3/2, B_1 -> Infinity: converges. *)
{"bertrand-24", "BertrandTest", Hold[Binomial[2 n, n]^3/64^n], n, {}, True, True, {}},
(* (Binomial[2n,n]/4^n)^p, p real: positive; B_0 = n (((2n + 2)/(2n + 1))^p - 1) -> p/2; p = 2: B_0 - 1 = O(1/n), B_1 -> 0 (diverges).  Term ~ (Pi n)^(-p/2).  Truth p > 2. *)
{"bertrand-25", "BertrandTest", Hold[(Binomial[2 n, n]/4^n)^p], n, {Assumptions -> Element[p, Reals]}, p > 2, True, {{p -> 1}, {p -> 2}, {p -> 3}, {p -> 5/2}, {p -> 0}}},
(* Pochhammer[1/2,n]/n!: q = (n + 1)/(n + 1/2), h = 1/2, B_0 -> 1/2 < 1: diverges.  Term ~ 1/Sqrt[Pi n]. *)
{"bertrand-26", "BertrandTest", Hold[Pochhammer[1/2, n]/n!], n, {}, False, True, {}},
(* Gamma[n + a]/Gamma[n + b], a, b real: q = (n + b)/(n + a) as in bertrand-22; term ~ n^(a - b), eventually positive.  Truth b > a + 1. *)
{"bertrand-27", "BertrandTest", Hold[Gamma[n + a]/Gamma[n + b]], n, {Assumptions -> Element[a, Reals] && Element[b, Reals]}, b > a + 1, True, {{a -> 0, b -> 2}, {a -> 0, b -> 1}, {a -> -1/2, b -> 1}, {a -> 3, b -> 1}, {a -> 1/2, b -> 5/2}}},
(* Pochhammer[a,n]/n!, a > 0: q = (n + 1)/(n + a), h = 1 - a < 1: B_0 -> 1 - a < 1, diverges for every a > 0 (term ~ n^(a - 1)/Gamma(a)). *)
{"bertrand-28", "BertrandTest", Hold[Pochhammer[a, n]/n!], n, {Assumptions -> a > 0}, False, True, {{a -> 1/2}, {a -> 1}, {a -> 3}}},
(* Binomial[2n,n] x^n, x > 0: q = (n + 1)/(2 (2n + 1) x) -> 1/(4x): B_0 -> +-Infinity off x = 1/4; at x = 1/4 q = 1 + 1/(2n + 1), B_0 -> 1/2: diverges.  Truth x < 1/4. *)
{"bertrand-29", "BertrandTest", Hold[Binomial[2 n, n] x^n], n, {Assumptions -> x > 0}, x < 1/4, True, {{x -> 1/8}, {x -> 1/4}, {x -> 1/2}, {x -> 1/5}}},
(* x^n/(n L), x > 0: x != 1: B_0 -> +-Infinity (conclusive); x = 1: B_1 -> 1 inconclusive, completed as divergent.  Truth x < 1. *)
{"bertrand-30", "BertrandTest", Hold[x^n/(n Log[n])], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 9/10}}},
(* x^n/(n L^2), x > 0: x = 1 gives B_1 -> 2: converges.  Conclusive everywhere.  Truth x <= 1. *)
{"bertrand-31", "BertrandTest", Hold[x^n/(n Log[n]^2)], n, {Assumptions -> x > 0}, x <= 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 11/10}}},
(* x^n/n^2, x > 0, depth 2: x != 1 gives +-Infinity; x = 1: B_0 -> 2, B_1, B_2 -> Infinity.  Truth x <= 1. *)
{"bertrand-32", {"BertrandTest", "Depth" -> 2}, Hold[x^n/n^2], n, {Assumptions -> x > 0}, x <= 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 3/2}}},
(* n^n/(E^n n!): q = E (1 + 1/n)^(-n) = Exp[1/(2n) - 1/(3n^2) + ...], B_0 -> 1/2 < 1: diverges.  Stirling: term ~ 1/Sqrt[2 Pi n]. *)
{"bertrand-33", "BertrandTest", Hold[n^n/(E^n n!)], n, {}, False, True, {}},
(* (n^n/(E^n n!))^2: q = Exp[1/n - 2/(3n^2) + ...] = 1 + 1/n - 1/(6n^2) + ..., B_0 - 1 ~ -1/(6n), B_1 -> 0: diverges.  Term ~ 1/(2 Pi n). *)
{"bertrand-34", "BertrandTest", Hold[(n^n/(E^n n!))^2], n, {}, False, True, {}},
(* (n^n/(E^n n!))^3: B_0 -> 3/2 > 1: converges.  Term ~ (2 Pi n)^(-3/2). *)
{"bertrand-35", "BertrandTest", Hold[(n^n/(E^n n!))^3], n, {}, True, True, {}},
(* E^(-L^q), q real: B_0 ~ n d/dn (L^q) = q L^(q - 1): -> Infinity for q > 1 (converges), -> 0 for q < 1 (diverges); q = 1: term 1/n, B_0 = 1, B_1 = 0 (diverges).  Conclusive everywhere.  Truth q > 1 (for q < 1 the term exceeds 1/n eventually). *)
{"bertrand-36", "BertrandTest", Hold[E^(-Log[n]^q)], n, {Assumptions -> Element[q, Reals]}, q > 1, True, {{q -> 1/2}, {q -> 1}, {q -> 2}, {q -> 0}, {q -> 3/2}}},
(* negative terms: -1/(n L^2) is one-signed; B_1 of -f -> 2: converges. *)
{"bertrand-37", "BertrandTest", Hold[-1/(n Log[n]^2)], n, {}, True, True, {}},
(* -1/(n L), depth 1: B_1 -> 1, inconclusive.  Divergent. *)
{"bertrand-38", "BertrandTest", Hold[-1/(n Log[n])], n, {}, False, False, {}},
(* -1/(n L), depth 2: B_2 -> 0: diverges. *)
{"bertrand-39", {"BertrandTest", "Depth" -> 2}, Hold[-1/(n Log[n])], n, {}, False, True, {}},
(* (-1)^n/(n L): not one-signed => inapplicable.  Converges by Leibniz (1/(n log n) decreases to 0). *)
{"bertrand-40", "BertrandTest", Hold[(-1)^n/(n Log[n])], n, {}, True, False, {}},
(* Sin[n]/n^2: not one-signed => inapplicable.  Absolutely convergent (|.| <= 1/n^2). *)
{"bertrand-41", {"BertrandTest", "Depth" -> 2}, Hold[Sin[n]/n^2], n, {}, True, False, {}},
(* n^2/2^n: q -> 2, B_0 -> Infinity: converges. *)
{"bertrand-42", "BertrandTest", Hold[n^2/2^n], n, {}, True, True, {}},
(* 2^n/n^5: q -> 1/2, B_0 -> -Infinity: diverges (term -> Infinity). *)
{"bertrand-43", "BertrandTest", Hold[2^n/n^5], n, {}, False, True, {}},
(* 1/n^2, depth 3: B_0 -> 2, B_1, B_2, B_3 -> Infinity: converges. *)
{"bertrand-44", {"BertrandTest", "Depth" -> 3}, Hold[1/n^2], n, {}, True, True, {}},
(* 1/(n^2 + 1) over both tails: each tail one-signed with B_0 -> 2: converges; every term defined. *)
{"bertrand-45", "BertrandTest", Hold[1/(n^2 + 1)], {n, -Infinity, Infinity}, {}, True, True, {}},
(* 1/n^2 towards -Infinity: the reflected term 1/m^2 has B_0 -> 2: converges. *)
{"bertrand-46", "BertrandTest", Hold[1/n^2], n, {Direction -> -1}, True, True, {}},
(* 1/(n L^2) from n = 1: the n = 1 term is 1/0, undefined, so the sum over {n, 1, Infinity} does not converge although the tail does (B_1 -> 2). *)
{"bertrand-47", "BertrandTest", Hold[1/(n Log[n]^2)], {n, 1, Infinity}, {}, False, True, {}},
(* 1/(n L^2) from n = 2: every term defined, B_1 -> 2: converges. *)
{"bertrand-48", "BertrandTest", Hold[1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, True, {}},
(* 1/(n L^p) under p > 1: B_1 -> p > 1 throughout: converges. *)
{"bertrand-49", "BertrandTest", Hold[1/(n Log[n]^p)], n, {Assumptions -> p > 1}, True, True, {{p -> 2}, {p -> 3/2}}},
(* 1/(n L^p) under 0 < p < 1: B_1 -> p < 1: diverges. *)
{"bertrand-50", "BertrandTest", Hold[1/(n Log[n]^p)], n, {Assumptions -> 0 < p < 1}, False, True, {{p -> 1/2}, {p -> 1/10}}},
(* n^(-1 - 1/L2) = Exp[-L - L/L2]: B_0 ~ n phi' = 1 + 1/L2 - 1/L2^2 -> 1, B_1 ~ L/L2 -> Infinity: converges (term << 1/(n L^2) since L/L2 >> 2 L2). *)
{"bertrand-51", "BertrandTest", Hold[1/n^(1 + 1/Log[Log[n]])], n, {}, True, True, {}},
(* n^(-1 - 1/L) = 1/(E n): B_0 = 1 exactly, B_1 = 0: diverges. *)
{"bertrand-52", "BertrandTest", Hold[1/n^(1 + 1/Log[n])], n, {}, False, True, {}},
(* invalid suboption value Depth -> 0 (valid range 1..4): unevaluated.  1/n^2 converges. *)
{"bertrand-53", {"BertrandTest", "Depth" -> 0}, Hold[1/n^2], n, {}, True, False, {}},
(* Depth -> 5: out of range => unevaluated.  Convergent (log scale, p = 2). *)
{"bertrand-54", {"BertrandTest", "Depth" -> 5}, Hold[1/(n Log[n]^2)], n, {}, True, False, {}},
(* Depth -> 7: out of range => unevaluated. *)
{"bertrand-55", {"BertrandTest", "Depth" -> 7}, Hold[1/(n Log[n]^2)], n, {}, True, False, {}},
(* Depth -> 1/2: not an integer => unevaluated.  Divergent. *)
{"bertrand-56", {"BertrandTest", "Depth" -> 1/2}, Hold[1/n], n, {}, False, False, {}},
(* Depth -> -1 => unevaluated. *)
{"bertrand-57", {"BertrandTest", "Depth" -> -1}, Hold[1/n^2], n, {}, True, False, {}},
(* unknown suboption "Sequence" for Bertrand => unevaluated. *)
{"bertrand-58", {"BertrandTest", "Sequence" -> n}, Hold[1/n^2], n, {}, True, False, {}},

(* ===================== KummerTest ===================== *)
(* 1/n, default b = n: rho = n (1 + 1/n) - (n + 1) = 0: inconclusive everywhere => unevaluated.  Harmonic series diverges. *)
{"kummer-01", "KummerTest", Hold[1/n], n, {}, False, False, {}},
(* same with explicit Sequence -> n. *)
{"kummer-02", {"KummerTest", "Sequence" -> n}, Hold[1/n], n, {}, False, False, {}},
(* 1/n^2, b = n: rho = n (1 + 1/n)^2 - n - 1 = 1 + 1/n -> 1 > 0: converges. *)
{"kummer-03", "KummerTest", Hold[1/n^2], n, {}, True, True, {}},
(* 1/n^p, b = n: rho -> p - 1; p < 1 with Sum 1/n divergent: diverges; p = 1 inconclusive (completed).  Truth p > 1. *)
{"kummer-04", {"KummerTest", "Sequence" -> n}, Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/n^p, b = 1: rho = (1 + 1/n)^p - 1 -> 0 for every p: conclusive nowhere => unevaluated.  Truth p > 1. *)
{"kummer-05", {"KummerTest", "Sequence" -> 1}, Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, False, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 2^(-n), b = 1: rho = 2 - 1 = 1 > 0: converges. *)
{"kummer-06", {"KummerTest", "Sequence" -> 1}, Hold[2^(-n)], n, {}, True, True, {}},
(* x^n, x > 0, b = 1: rho = 1/x - 1: > 0 for x < 1; < 0 for x > 1 and Sum 1 diverges; x = 1 inconclusive (completed: divergent).  Truth x < 1. *)
{"kummer-07", {"KummerTest", "Sequence" -> 1}, Hold[x^n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 1/3}}},
(* n!/n^n, b = 1: q = (1 + 1/n)^n -> E, rho = E - 1 > 0: converges. *)
{"kummer-08", {"KummerTest", "Sequence" -> 1}, Hold[n!/n^n], n, {}, True, True, {}},
(* n^n/n!, b = 1: q = (n/(n + 1))^n -> 1/E, rho = 1/E - 1 < 0, Sum 1 diverges: diverges. *)
{"kummer-09", {"KummerTest", "Sequence" -> 1}, Hold[n^n/n!], n, {}, False, True, {}},
(* 1/(n L^2), b = n L: rho ~ B_1 - 1 -> 1 > 0: converges. *)
{"kummer-10", {"KummerTest", "Sequence" -> n Log[n]}, Hold[1/(n Log[n]^2)], n, {}, True, True, {}},
(* 1/(n L), b = n L = 1/a_n: rho = 0 exactly: inconclusive => unevaluated.  Divergent. *)
{"kummer-11", {"KummerTest", "Sequence" -> n Log[n]}, Hold[1/(n Log[n])], n, {}, False, False, {}},
(* 1/(n L^p), b = n L: rho -> p - 1; p < 1 with Sum 1/(n L) divergent: diverges.  Truth p > 1. *)
{"kummer-12", {"KummerTest", "Sequence" -> n Log[n]}, Hold[1/(n Log[n]^p)], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 5/4}}},
(* 1/(n L L2^2), b = n L: rho ~ B_1 - 1 -> 0: inconclusive => unevaluated; convergent (integral -1/L2). *)
{"kummer-13", {"KummerTest", "Sequence" -> n Log[n]}, Hold[1/(n Log[n] Log[Log[n]]^2)], n, {}, True, False, {}},
(* 1/(n L L2^2), b = n L L2: rho ~ B_2 - 1 -> 1 > 0: converges. *)
{"kummer-14", {"KummerTest", "Sequence" -> n Log[n] Log[Log[n]]}, Hold[1/(n Log[n] Log[Log[n]]^2)], n, {}, True, True, {}},
(* 1/(n L L2), b = n L L2 = 1/a_n: rho = 0: inconclusive.  Divergent. *)
{"kummer-15", {"KummerTest", "Sequence" -> n Log[n] Log[Log[n]]}, Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, False, {}},
(* 1/(n L L2), b = n L: rho ~ B_1 - 1 -> 0: inconclusive.  Divergent. *)
{"kummer-16", {"KummerTest", "Sequence" -> n Log[n]}, Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, False, {}},
(* 1/n, b = n L: rho = (n + 1) (L - Log[n + 1]) -> -1 < 0, Sum 1/(n L) diverges: diverges. *)
{"kummer-17", {"KummerTest", "Sequence" -> n Log[n]}, Hold[1/n], n, {}, False, True, {}},
(* 1/n^p, b = n L: rho ~ B_1 - 1: +Infinity (p > 1), -Infinity (p < 1), -1 (p = 1); Sum 1/(n L) diverges: conclusive everywhere.  Truth p > 1. *)
{"kummer-18", {"KummerTest", "Sequence" -> n Log[n]}, Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/n^3, b = n^2 as a pure function: rho = n^2 (1 + 1/n)^3 - (n + 1)^2 = n + 2 + 1/n -> Infinity: converges. *)
{"kummer-19", {"KummerTest", "Sequence" -> (#^2 &)}, Hold[1/n^3], n, {}, True, True, {}},
(* 1/n, b = n^2: rho = -n - 1 -> -Infinity, but Sum 1/n^2 converges: inconclusive => unevaluated.  Divergent. *)
{"kummer-20", {"KummerTest", "Sequence" -> (#^2 &)}, Hold[1/n], n, {}, False, False, {}},
(* 1/n^(3/2), b = n^2: rho ~ -n/2 -> -Infinity, Sum 1/n^2 converges: inconclusive => unevaluated, although convergent. *)
{"kummer-21", {"KummerTest", "Sequence" -> n^2}, Hold[1/n^(3/2)], n, {}, True, False, {}},
(* 1/n^p, b = n^2: rho = (p - 2) n + p (p - 1)/2 - 1 + O(1/n): conclusive (converges) only for p > 2; p <= 2 inconclusive (Sum 1/n^2 converges), completed by the engine.  Truth p > 1. *)
{"kummer-22", {"KummerTest", "Sequence" -> n^2}, Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 3}, {p -> 2}, {p -> 3/2}, {p -> 1}, {p -> 1/2}}},
(* b = -n is not positive: inapplicable.  1/n^2 converges. *)
{"kummer-23", {"KummerTest", "Sequence" -> -n}, Hold[1/n^2], n, {}, True, False, {}},
(* b = (-1)^n n is not eventually positive: inapplicable. *)
{"kummer-24", {"KummerTest", "Sequence" -> (-1)^n n}, Hold[1/n^2], n, {}, True, False, {}},
(* b = n - 10 is eventually positive: rho = (n - 10)(1 + 1/n)^2 - (n - 9) -> 1 > 0: converges. *)
{"kummer-25", {"KummerTest", "Sequence" -> n - 10}, Hold[1/n^2], n, {}, True, True, {}},
(* -1/n^2: one-signed (negative), rho for -f -> 1: converges. *)
{"kummer-26", "KummerTest", Hold[-1/n^2], n, {}, True, True, {}},
(* (-1)^n/n: not one-signed => inapplicable.  Leibniz: converges. *)
{"kummer-27", "KummerTest", Hold[(-1)^n/n], n, {}, True, False, {}},
(* Cos[n]/n^2: not one-signed => inapplicable.  Absolutely convergent. *)
{"kummer-28", "KummerTest", Hold[Cos[n]/n^2], n, {}, True, False, {}},
(* 1/n!, b = 1: rho = n + 1 - 1 -> Infinity: converges. *)
{"kummer-29", {"KummerTest", "Sequence" -> 1}, Hold[1/n!], n, {}, True, True, {}},
(* Binomial[2n,n]/4^n, b = n: q = (2n + 2)/(2n + 1), rho = -(n + 1)/(2n + 1) -> -1/2 < 0, Sum 1/n diverges: diverges (term ~ 1/Sqrt[Pi n]). *)
{"kummer-30", "KummerTest", Hold[Binomial[2 n, n]/4^n], n, {}, False, True, {}},
(* Binomial[2n,n]^2/16^n, b = n: rho = -(n + 1)/(2n + 1)^2 -> 0: inconclusive => unevaluated.  Divergent (~ 1/(Pi n)). *)
{"kummer-31", "KummerTest", Hold[Binomial[2 n, n]^2/16^n], n, {}, False, False, {}},
(* Binomial[2n,n]^2/16^n, b = n L: rho ~ B_1 - 1 = L (B_0 - 1) - 1 -> -1 < 0, Sum 1/(n L) diverges: diverges. *)
{"kummer-32", {"KummerTest", "Sequence" -> n Log[n]}, Hold[Binomial[2 n, n]^2/16^n], n, {}, False, True, {}},
(* Binomial[2n,n]^3/64^n, b = n: h = 3/2, rho -> 1/2 > 0: converges. *)
{"kummer-33", "KummerTest", Hold[Binomial[2 n, n]^3/64^n], n, {}, True, True, {}},
(* n!/Pochhammer[c,n], c > 0, b = n: q = (n + c)/(n + 1), rho = (n (c - 2) - 1)/(n + 1) -> c - 2: conclusive off c = 2 (c = 2: term 1/(n + 1)).  Term ~ Gamma(c) n^(1 - c).  Truth c > 2. *)
{"kummer-34", "KummerTest", Hold[n!/Pochhammer[c, n]], n, {Assumptions -> c > 0}, c > 2, True, {{c -> 1}, {c -> 2}, {c -> 3}, {c -> 5/2}}},
(* x^n/n^2, x > 0, b = n: rho = (n + 1)^2/(n x) - n - 1: +-Infinity off x = 1; x = 1: rho = (n + 1)/n -> 1: converges.  Truth x <= 1. *)
{"kummer-35", "KummerTest", Hold[x^n/n^2], n, {Assumptions -> x > 0}, x <= 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 3/2}}},
(* x^n/n, x > 0, b = n: rho = (n + 1)(1/x - 1): conclusive off x = 1, rho = 0 at x = 1 (completed: harmonic).  Truth x < 1. *)
{"kummer-36", "KummerTest", Hold[x^n/n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 9/10}}},
(* 1/n^2, b = L: rho = L (1 + 1/n)^2 - Log[n + 1] = (2L - 1)/n + ... -> 0: inconclusive => unevaluated. *)
{"kummer-37", {"KummerTest", "Sequence" -> Log[n]}, Hold[1/n^2], n, {}, True, False, {}},
(* 1/n^2, b = Sqrt[n]: rho = 2/Sqrt[n] - 1/(2 Sqrt[n]) + ... -> 0: inconclusive. *)
{"kummer-38", {"KummerTest", "Sequence" -> Sqrt[n]}, Hold[1/n^2], n, {}, True, False, {}},
(* 2^(-n), b = Sqrt[n]: rho = 2 Sqrt[n] - Sqrt[n + 1] -> Infinity: converges. *)
{"kummer-39", {"KummerTest", "Sequence" -> Sqrt[n]}, Hold[2^(-n)], n, {}, True, True, {}},
(* 2^n, b = n: rho = n/2 - n - 1 -> -Infinity, Sum 1/n diverges: diverges. *)
{"kummer-40", "KummerTest", Hold[2^n], n, {}, False, True, {}},
(* n^2, b = n: rho = (n^3 - (n + 1)^3)/(n + 1)^2 -> -3, Sum 1/n diverges: diverges. *)
{"kummer-41", "KummerTest", Hold[n^2], n, {}, False, True, {}},
(* 2^n, b = n^2: rho = n^2/2 - (n + 1)^2 -> -Infinity but Sum 1/n^2 converges: inconclusive => unevaluated.  Divergent. *)
{"kummer-42", {"KummerTest", "Sequence" -> n^2}, Hold[2^n], n, {}, False, False, {}},
(* 2^(-n), b = n^2: rho = 2 n^2 - (n + 1)^2 -> Infinity: converges. *)
{"kummer-43", {"KummerTest", "Sequence" -> n^2}, Hold[2^(-n)], n, {}, True, True, {}},
(* 1/n^2, b = 1/n (positive, Sum n diverges): rho = (n + 1)^2/n^3 - 1/(n + 1) -> 0: inconclusive. *)
{"kummer-44", {"KummerTest", "Sequence" -> 1/n}, Hold[1/n^2], n, {}, True, False, {}},
(* 1/n!, b = 1/n: rho = (n + 1)/n - 1/(n + 1) -> 1 > 0: converges. *)
{"kummer-45", {"KummerTest", "Sequence" -> 1/n}, Hold[1/n!], n, {}, True, True, {}},
(* n!, b = 1/n: q = 1/(n + 1), rho = 1/(n (n + 1)) - 1/(n + 1) -> 0: inconclusive.  Divergent. *)
{"kummer-46", {"KummerTest", "Sequence" -> 1/n}, Hold[n!], n, {}, False, False, {}},
(* 1/(n L^2), b = n L^2 = 1/a_n: rho = 0 exactly: inconclusive; convergent. *)
{"kummer-47", {"KummerTest", "Sequence" -> n Log[n]^2}, Hold[1/(n Log[n]^2)], n, {}, True, False, {}},
(* 1/n, b = n L^2: rho = (n + 1)(L^2 - Log[n + 1]^2) ~ -2L -> -Infinity, Sum 1/(n L^2) converges: inconclusive.  Divergent. *)
{"kummer-48", {"KummerTest", "Sequence" -> n Log[n]^2}, Hold[1/n], n, {}, False, False, {}},
(* 1/n^2, b = n L^2: rho ~ L^2 - 2L -> Infinity: converges. *)
{"kummer-49", {"KummerTest", "Sequence" -> n Log[n]^2}, Hold[1/n^2], n, {}, True, True, {}},
(* 1/(n L^2), default b = n: rho = B_0 - 1 ~ 2/L -> 0: inconclusive => unevaluated; convergent. *)
{"kummer-50", "KummerTest", Hold[1/(n Log[n]^2)], n, {}, True, False, {}},
(* 1/n^2, b = n Log[n] as a pure function: rho ~ B_1 - 1 -> Infinity: converges. *)
{"kummer-51", {"KummerTest", "Sequence" -> (# Log[#] &)}, Hold[1/n^2], n, {}, True, True, {}},
(* x^n under 0 < x < 1, b = 1: rho = 1/x - 1 > 0: converges. *)
{"kummer-52", {"KummerTest", "Sequence" -> 1}, Hold[x^n], n, {Assumptions -> 0 < x < 1}, True, True, {{x -> 1/2}, {x -> 9/10}}},
(* b = 1 as a pure function on 2^(-n): rho = 1 > 0: converges. *)
{"kummer-53", {"KummerTest", "Sequence" -> (1 &)}, Hold[2^(-n)], n, {}, True, True, {}},
(* b = 0 is not positive: inapplicable. *)
{"kummer-54", {"KummerTest", "Sequence" -> 0}, Hold[1/n^2], n, {}, True, False, {}},
(* unknown suboption "Depth" for Kummer => unevaluated. *)
{"kummer-55", {"KummerTest", "Depth" -> 2}, Hold[1/n^2], n, {}, True, False, {}},
(* unknown suboption "Foo" => unevaluated. *)
{"kummer-56", {"KummerTest", "Foo" -> 1}, Hold[1/n^2], n, {}, True, False, {}},

(* ===================== CondensationTest ===================== *)
(* 1/n^p, p > 0 (decreasing), u = 2^n: condensed 2^(n (1 - p)), geometric: converges iff p > 1. *)
{"condense-01", "CondensationTest", Hold[1/n^p], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/(n L^p), p > 0: condensed 2^n/(2^n (n Log[2])^p) = (n Log[2])^(-p): converges iff p > 1. *)
{"condense-02", "CondensationTest", Hold[1/(n Log[n]^p)], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/(n L): condensed 1/(n Log[2]), harmonic: diverges (condensation is conclusive where Bertrand depth 1 is not). *)
{"condense-03", "CondensationTest", Hold[1/(n Log[n])], n, {}, False, True, {}},
(* 1/(n L L2): condensed 1/(Log[2] n Log[n Log[2]]) ~ 1/(n Log[n] Log[2]): diverges. *)
{"condense-04", "CondensationTest", Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, True, {}},
(* 1/(n L L2^2): condensed ~ 1/(Log[2] n Log[n]^2): converges. *)
{"condense-05", "CondensationTest", Hold[1/(n Log[n] Log[Log[n]]^2)], n, {}, True, True, {}},
(* 1/n^2, u = 3^n: condensed (3^(n+1) - 3^n) 3^(-2n) = 2 3^(-n): converges. *)
{"condense-06", {"CondensationTest", "Sequence" -> 3^n}, Hold[1/n^2], n, {}, True, True, {}},
(* 1/(n L), u = 3^n: condensed 2 3^n/(3^n n Log[3]) = 2/(n Log[3]): diverges. *)
{"condense-07", {"CondensationTest", "Sequence" -> 3^n}, Hold[1/(n Log[n])], n, {}, False, True, {}},
(* 1/n^p, p > 0, u = n^2 (Delta u = 2n + 1, ratio -> 1): condensed (2n + 1) n^(-2p): converges iff 2p - 1 > 1 iff p > 1. *)
{"condense-08", {"CondensationTest", "Sequence" -> n^2}, Hold[1/n^p], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/4}}},
(* 1/n^2, u = n^3: condensed (3n^2 + 3n + 1)/n^6: converges. *)
{"condense-09", {"CondensationTest", "Sequence" -> n^3}, Hold[1/n^2], n, {}, True, True, {}},
(* 1/n, u = n^3: condensed (3n^2 + 3n + 1)/n^3 ~ 3/n: diverges. *)
{"condense-10", {"CondensationTest", "Sequence" -> n^3}, Hold[1/n], n, {}, False, True, {}},
(* 1/n^p, p > 0, u = n^3: condensed ~ 3 n^(2 - 3p): converges iff 3p - 2 > 1 iff p > 1. *)
{"condense-11", {"CondensationTest", "Sequence" -> n^3}, Hold[1/n^p], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 2/3}}},
(* u = 2^(n^2): Delta u(n+1)/Delta u(n) ~ 2^(2n + 3) unbounded: Schlomilch fails => inapplicable.  1/n^2 converges. *)
{"condense-12", {"CondensationTest", "Sequence" -> 2^(n^2)}, Hold[1/n^2], n, {}, True, False, {}},
(* u = 2^(n^2) on 1/n: inapplicable.  Divergent. *)
{"condense-13", {"CondensationTest", "Sequence" -> 2^(n^2)}, Hold[1/n], n, {}, False, False, {}},
(* u = n^(3/2) is not integer-valued => inapplicable. *)
{"condense-14", {"CondensationTest", "Sequence" -> n^(3/2)}, Hold[1/n^2], n, {}, True, False, {}},
(* u = n!: Delta ratio = (n + 1)^2/n unbounded => inapplicable. *)
{"condense-15", {"CondensationTest", "Sequence" -> n!}, Hold[1/n^2], n, {}, True, False, {}},
(* u = n^n: Delta ratio ~ E (n + 2) unbounded => inapplicable. *)
{"condense-16", {"CondensationTest", "Sequence" -> n^n}, Hold[1/n^2], n, {}, True, False, {}},
(* u = 2^(2^n): Delta ratio ~ 2^(2^n) unbounded => inapplicable. *)
{"condense-17", {"CondensationTest", "Sequence" -> 2^(2^n)}, Hold[1/n^2], n, {}, True, False, {}},
(* u = Sqrt[n]: not integer-valued (and Delta u -> 0) => inapplicable. *)
{"condense-18", {"CondensationTest", "Sequence" -> Sqrt[n]}, Hold[1/n^2], n, {}, True, False, {}},
(* u = n/2: not integer-valued => inapplicable. *)
{"condense-19", {"CondensationTest", "Sequence" -> n/2}, Hold[1/n^2], n, {}, True, False, {}},
(* u = -2^n: decreasing => inapplicable. *)
{"condense-20", {"CondensationTest", "Sequence" -> -2^n}, Hold[1/n^2], n, {}, True, False, {}},
(* u = 1: constant, not increasing => inapplicable. *)
{"condense-21", {"CondensationTest", "Sequence" -> 1}, Hold[1/n^2], n, {}, True, False, {}},
(* (2 + (-1)^n)/n^2: positive, not eventually monotone => inapplicable.  Converges (<= 3/n^2). *)
{"condense-22", "CondensationTest", Hold[(2 + (-1)^n)/n^2], n, {}, True, False, {}},
(* Sin[n]^2/n^2: not monotone (and has no positive lower envelope) => inapplicable.  Converges (<= 1/n^2). *)
{"condense-23", "CondensationTest", Hold[Sin[n]^2/n^2], n, {}, True, False, {}},
(* Log[n]: increasing => inapplicable.  Divergent (term -> Infinity). *)
{"condense-24", "CondensationTest", Hold[Log[n]], n, {}, False, False, {}},
(* (-1)^n/n: not one-signed => inapplicable.  Leibniz: converges. *)
{"condense-25", "CondensationTest", Hold[(-1)^n/n], n, {}, True, False, {}},
(* -1/(n L^2): one-signed; -f decreasing, condensed (n Log[2])^(-2): converges. *)
{"condense-26", "CondensationTest", Hold[-1/(n Log[n]^2)], n, {}, True, True, {}},
(* -1/(n L): condensed -1/(n Log[2]): diverges. *)
{"condense-27", "CondensationTest", Hold[-1/(n Log[n])], n, {}, False, True, {}},
(* E^(-Sqrt[n]): decreasing; condensed 2^n E^(-2^(n/2)): converges (root test). *)
{"condense-28", "CondensationTest", Hold[E^(-Sqrt[n])], n, {}, True, True, {}},
(* E^(-Sqrt[n]), u = n^2: condensed (2n + 1) E^(-n): converges. *)
{"condense-29", {"CondensationTest", "Sequence" -> n^2}, Hold[E^(-Sqrt[n])], n, {}, True, True, {}},
(* 1/L^2: decreasing; condensed 2^n/(n Log[2])^2 -> Infinity: diverges. *)
{"condense-30", "CondensationTest", Hold[1/Log[n]^2], n, {}, False, True, {}},
(* 1/L^p, p > 0: condensed 2^n (n Log[2])^(-p) -> Infinity: diverges for every p. *)
{"condense-31", "CondensationTest", Hold[1/Log[n]^p], n, {Assumptions -> p > 0}, False, True, {{p -> 1}, {p -> 3}, {p -> 1/2}}},
(* L^(-L) = E^(-L L2): decreasing; condensed 2^n (n Log[2])^(-n Log[2]): root -> 0: converges. *)
{"condense-32", "CondensationTest", Hold[1/Log[n]^Log[n]], n, {}, True, True, {}},
(* L^(-L2) = E^(-L2^2): decreasing; L2^2 << L so the term >> 1/n: diverges; condensed 2^n E^(-Log[n Log[2]]^2) -> Infinity. *)
{"condense-33", "CondensationTest", Hold[1/Log[n]^Log[Log[n]]], n, {}, False, True, {}},
(* 1/(n L), u = n^2: condensed (2n + 1)/(n^2 2 Log[n]) ~ 1/(n Log[n]): diverges. *)
{"condense-34", {"CondensationTest", "Sequence" -> n^2}, Hold[1/(n Log[n])], n, {}, False, True, {}},
(* 1/(n L^p), p > 0, u = n^2: condensed ~ 2^(1 - p)/(n Log[n]^p): converges iff p > 1. *)
{"condense-35", {"CondensationTest", "Sequence" -> n^2}, Hold[1/(n Log[n]^p)], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/(n^p L^q), p > 0 (eventually decreasing for every real q), u = 2^n: condensed 2^(n (1 - p)) (n Log[2])^(-q): p > 1 converges, p < 1 diverges, p = 1 iff q > 1. *)
{"condense-36", "CondensationTest", Hold[1/(n^p Log[n]^q)], n, {Assumptions -> p > 0 && Element[q, Reals]}, p > 1 || (p == 1 && q > 1), True, {{p -> 2, q -> -3}, {p -> 1, q -> 2}, {p -> 1, q -> 1}, {p -> 1, q -> 0}, {p -> 1/2, q -> 5}}},
(* n^2/2^n: eventually decreasing (n >= 3); condensed 2^n 4^n 2^(-2^n): converges. *)
{"condense-37", "CondensationTest", Hold[n^2/2^n], n, {}, True, True, {}},
(* n^(-1 - 1/L2): decreasing; condensed 2^(-n/Log[n Log[2]]) = E^(-n Log[2]/Log[n Log[2]]): converges (beats any n^(-2)). *)
{"condense-38", "CondensationTest", Hold[1/n^(1 + 1/Log[Log[n]])], n, {}, True, True, {}},
(* n^(-1 - 1/L) = 1/(E n): condensed 1/E: diverges. *)
{"condense-39", "CondensationTest", Hold[1/n^(1 + 1/Log[n])], n, {}, False, True, {}},
(* 1/(n L^2), u = 4^n: condensed 3/(n Log[4])^2: converges. *)
{"condense-40", {"CondensationTest", "Sequence" -> 4^n}, Hold[1/(n Log[n]^2)], n, {}, True, True, {}},
(* 1/n^2, u = 2^n + n: integer, increasing, Delta ratio (2^(n+1) + 1)/(2^n + 1) -> 2; condensed (2^n + 1)/(2^n + n)^2 ~ 2^(-n): converges. *)
{"condense-41", {"CondensationTest", "Sequence" -> 2^n + n}, Hold[1/n^2], n, {}, True, True, {}},
(* 1/n^2, u = n^2 as a pure function: condensed (2n + 1)/n^4: converges. *)
{"condense-42", {"CondensationTest", "Sequence" -> (#^2 &)}, Hold[1/n^2], n, {}, True, True, {}},
(* 1/n, u = 2^n as a pure function: condensed 1: diverges. *)
{"condense-43", {"CondensationTest", "Sequence" -> (2^# &)}, Hold[1/n], n, {}, False, True, {}},
(* 1/n^p under p > 1: condensed geometric with ratio 2^(1 - p) < 1: converges. *)
{"condense-44", "CondensationTest", Hold[1/n^p], n, {Assumptions -> p > 1}, True, True, {{p -> 2}, {p -> 3/2}}},
(* 1/n^p under 0 < p < 1: condensed ratio 2^(1 - p) > 1: diverges. *)
{"condense-45", "CondensationTest", Hold[1/n^p], n, {Assumptions -> 0 < p < 1}, False, True, {{p -> 1/2}, {p -> 1/10}}},
(* unknown suboption "Foo" => unevaluated. *)
{"condense-46", {"CondensationTest", "Foo" -> 1}, Hold[1/n^2], n, {}, True, False, {}},
(* "Depth" is not a Condensation suboption => unevaluated. *)
{"condense-47", {"CondensationTest", "Depth" -> 2}, Hold[1/n^2], n, {}, True, False, {}},
(* u = Floor[n^(3/2)]: integer-valued, strictly increasing (Delta u ~ (3/2) Sqrt[n] >= 1), Delta ratio -> 1: valid Schlomilch sequence; condensed ~ (3/2) n^(1/2)/n^3: converges. *)
{"condense-48", {"CondensationTest", "Sequence" -> Floor[n^(3/2)]}, Hold[1/n^2], n, {}, True, True, {}},
(* 1/(n L^2) from n = 2: every term defined; condensed (n Log[2])^(-2): converges. *)
{"condense-49", "CondensationTest", Hold[1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, True, {}},
(* 1/(n^2 L): condensed 2^(-n)/(n Log[2]): converges. *)
{"condense-50", "CondensationTest", Hold[1/(n^2 Log[n])], n, {}, True, True, {}},
(* 1/(n L L2), u = n^2: condensed (2n + 1)/(n^2 2 L Log[2 L]) ~ 1/(n L L2): diverges. *)
{"condense-51", {"CondensationTest", "Sequence" -> n^2}, Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, True, {}},
(* 1/n^2 under the default Cauchy sequence written out: u = 2^n: condensed 2^(-n): converges. *)
{"condense-52", {"CondensationTest", "Sequence" -> 2^n}, Hold[1/n^2], n, {}, True, True, {}},

(* ===================== ErmakoffTest ===================== *)
(* 1/x^p, p > 0: E^x E^(-p x)/x^(-p) = x^p E^((1 - p) x): 0 (p > 1), Infinity (p < 1), x -> Infinity (p = 1): conclusive everywhere.  Truth p > 1. *)
{"ermakoff-01", "ErmakoffTest", Hold[1/n^p], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 1/(x L): E^x f(E^x) = 1/x, ratio = L -> Infinity > 1: diverges. *)
{"ermakoff-02", "ErmakoffTest", Hold[1/(n Log[n])], n, {}, False, True, {}},
(* 1/(x L^2): ratio = L^2/x -> 0 < 1: converges. *)
{"ermakoff-03", "ErmakoffTest", Hold[1/(n Log[n]^2)], n, {}, True, True, {}},
(* 1/(x L^p), p real (eventually decreasing for every real p): ratio = x^(1 - p) L^p: 0 (p > 1), Infinity (p < 1), L (p = 1).  Truth p > 1. *)
{"ermakoff-04", "ErmakoffTest", Hold[1/(n Log[n]^p)], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 0}}},
(* 1/(x L L2): E^x f(E^x) = 1/(x L), ratio = L2 -> Infinity: diverges. *)
{"ermakoff-05", "ErmakoffTest", Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, True, {}},
(* 1/(x L L2^2): ratio = L2^2/L -> 0: converges. *)
{"ermakoff-06", "ErmakoffTest", Hold[1/(n Log[n] Log[Log[n]]^2)], n, {}, True, True, {}},
(* 1/(x L L2 L3): ratio = L3 -> Infinity: diverges. *)
{"ermakoff-07", "ErmakoffTest", Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]])], n, {}, False, True, {}},
(* 1/(x L L2 L3^2): ratio = L3^2/L2 -> 0: converges. *)
{"ermakoff-08", "ErmakoffTest", Hold[1/(n Log[n] Log[Log[n]] Log[Log[Log[n]]]^2)], n, {}, True, True, {}},
(* 1/(x L L2^p), p real: E^x f(E^x) = 1/(x L^p), ratio = L^(1 - p) L2^p: 0 (p > 1), Infinity (p < 1), L2 (p = 1).  Truth p > 1. *)
{"ermakoff-09", "ErmakoffTest", Hold[1/(n Log[n] Log[Log[n]]^p)], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 5/4}}},
(* E^(-Sqrt[x]): ratio = E^x E^(-E^(x/2))/E^(-Sqrt[x]) -> 0: converges. *)
{"ermakoff-10", "ErmakoffTest", Hold[E^(-Sqrt[n])], n, {}, True, True, {}},
(* E^(-x^(1/3)): ratio E^(x - E^(x/3) + x^(1/3)) -> 0: converges. *)
{"ermakoff-11", "ErmakoffTest", Hold[E^(-n^(1/3))], n, {}, True, True, {}},
(* 1/L^2: ratio = E^x L^2/x^2 -> Infinity: diverges. *)
{"ermakoff-12", "ErmakoffTest", Hold[1/Log[n]^2], n, {}, False, True, {}},
(* L^(-L): E^x f(E^x) = E^(x - x Log[x]); ratio = E^(x - x Log[x] + L L2) -> 0: converges. *)
{"ermakoff-13", "ErmakoffTest", Hold[1/Log[n]^Log[n]], n, {}, True, True, {}},
(* L^(-L2) = E^(-L2^2): E^x f(E^x) = E^(x - L^2), ratio = E^(x - L^2 + L2^2) -> Infinity: diverges. *)
{"ermakoff-14", "ErmakoffTest", Hold[1/Log[n]^Log[Log[n]]], n, {}, False, True, {}},
(* E^(-L^q), q > 0: ratio = E^(x - x^q + L^q): 0 (q > 1), Infinity (q < 1), x (q = 1, term 1/n).  Truth q > 1. *)
{"ermakoff-15", "ErmakoffTest", Hold[E^(-Log[n]^q)], n, {Assumptions -> q > 0}, q > 1, True, {{q -> 1/2}, {q -> 1}, {q -> 2}, {q -> 3/2}}},
(* L^q/x, q real (eventually decreasing): ratio = x^(q + 1)/L^q: Infinity (q > -1), 0 (q < -1), L (q = -1).  Truth q < -1. *)
{"ermakoff-16", "ErmakoffTest", Hold[Log[n]^q/n], n, {Assumptions -> Element[q, Reals]}, q < -1, True, {{q -> -2}, {q -> -1}, {q -> 0}, {q -> -3/2}}},
(* L^q/x^2, q real: ratio = x^(q + 2) E^(-x)/L^q -> 0 for every q: converges. *)
{"ermakoff-17", "ErmakoffTest", Hold[Log[n]^q/n^2], n, {Assumptions -> Element[q, Reals]}, True, True, {{q -> 0}, {q -> 5}, {q -> -5}}},
(* x^t/t with 0 < x <= 1 (decreasing): ratio = t x^(E^t - t): 0 (x < 1), t -> Infinity (x = 1).  Truth x < 1. *)
{"ermakoff-18", "ErmakoffTest", Hold[x^n/n], n, {Assumptions -> 0 < x <= 1}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 1/10}, {x -> 99/100}}},
(* 1/(x^p L), p > 0: ratio = E^((1 - p) x) x^(p - 1) L: 0 (p > 1), Infinity (p < 1), L (p = 1).  Truth p > 1. *)
{"ermakoff-19", "ErmakoffTest", Hold[1/(n^p Log[n])], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}, {p -> 3/2}}},
(* 2^(-x): ratio = E^x 2^(x - E^x) -> 0: converges. *)
{"ermakoff-20", "ErmakoffTest", Hold[2^(-n)], n, {}, True, True, {}},
(* 1/n! (1/Gamma[x + 1], decreasing for x > 1/2): ratio E^x Gamma[x + 1]/Gamma[E^x + 1] -> 0: converges. *)
{"ermakoff-21", "ErmakoffTest", Hold[1/n!], n, {}, True, True, {}},
(* 1/Gamma[x]: ratio -> 0: converges. *)
{"ermakoff-22", "ErmakoffTest", Hold[1/Gamma[n]], n, {}, True, True, {}},
(* x^2/2^x: eventually decreasing; ratio E^(3x) 2^(x - E^x)/x^2 -> 0: converges. *)
{"ermakoff-23", "ErmakoffTest", Hold[n^2/2^n], n, {}, True, True, {}},
(* L/x^2: ratio = x^3 E^(-x)/L -> 0: converges. *)
{"ermakoff-24", "ErmakoffTest", Hold[Log[n]/n^2], n, {}, True, True, {}},
(* E^(-x/L): ratio = E^(x - E^x/x + x/L) -> 0: converges. *)
{"ermakoff-25", "ErmakoffTest", Hold[Exp[-n/Log[n]]], n, {}, True, True, {}},
(* x^(-L2) = E^(-L L2): E^x f(E^x) = E^(x - x Log[x]), ratio -> 0: converges. *)
{"ermakoff-26", "ErmakoffTest", Hold[1/n^Log[Log[n]]], n, {}, True, True, {}},
(* L2/(x L): E^x f(E^x) = Log[x]/x, ratio = L^2/L2 -> Infinity: diverges (integral L2^2/2). *)
{"ermakoff-27", "ErmakoffTest", Hold[Log[Log[n]]/(n Log[n])], n, {}, False, True, {}},
(* x^(-1 - 1/L2): E^x f(E^x) = E^(-x/Log[x]), f = E^(-L - L/L2); ratio = x E^(L/L2 - x/Log[x]) -> 0: converges. *)
{"ermakoff-28", "ErmakoffTest", Hold[1/n^(1 + 1/Log[Log[n]])], n, {}, True, True, {}},
(* x^(-1 - 1/L) = 1/(E x): ratio = x -> Infinity: diverges. *)
{"ermakoff-29", "ErmakoffTest", Hold[1/n^(1 + 1/Log[n])], n, {}, False, True, {}},
(* x^(-1 - 1/Sqrt[L]) = E^(-L - Sqrt[L]): E^x f(E^x) = E^(-Sqrt[x]); ratio = x E^(Sqrt[L] - Sqrt[x]) -> 0: converges (Sqrt[L] >> 2 L2). *)
{"ermakoff-30", "ErmakoffTest", Hold[1/n^(1 + 1/Sqrt[Log[n]])], n, {}, True, True, {}},
(* x^(-1 - 1/L^2) = E^(-L - 1/L): term ~ 1/n; E^x f(E^x) = E^(-1/x), ratio = x E^(1/L - 1/x) -> Infinity: diverges. *)
{"ermakoff-31", "ErmakoffTest", Hold[1/n^(1 + 1/Log[n]^2)], n, {}, False, True, {}},
(* Sin[1/x]: decreasing for x > 2/Pi; ratio = E^x Sin[E^(-x)]/Sin[1/x] ~ x -> Infinity: diverges (term ~ 1/n). *)
{"ermakoff-32", "ErmakoffTest", Hold[Sin[1/n]], n, {}, False, True, {}},
(* Sin[1/x^2]: ratio ~ E^(-x) x^2 -> 0: converges. *)
{"ermakoff-33", "ErmakoffTest", Hold[Sin[1/n^2]], n, {}, True, True, {}},
(* x Sin[1/x]^2 = 1/x - 1/(3 x^3) + ...: eventually decreasing; ratio ~ x -> Infinity: diverges. *)
{"ermakoff-34", "ErmakoffTest", Hold[n Sin[1/n]^2], n, {}, False, True, {}},
(* -E^(-Sqrt[n]): one-signed (negative); -f as ermakoff-10: converges. *)
{"ermakoff-35", "ErmakoffTest", Hold[-E^(-Sqrt[n])], n, {}, True, True, {}},
(* -1/(n L): -f as ermakoff-02: diverges. *)
{"ermakoff-36", "ErmakoffTest", Hold[-1/(n Log[n])], n, {}, False, True, {}},
(* (2 + Sin[x])/x^2: positive, not eventually decreasing (derivative changes sign) => inapplicable.  Converges (<= 3/n^2). *)
{"ermakoff-37", "ErmakoffTest", Hold[(2 + Sin[n])/n^2], n, {}, True, False, {}},
(* (2 + Cos[x])/x: not eventually decreasing => inapplicable.  Diverges (>= 1/n). *)
{"ermakoff-38", "ErmakoffTest", Hold[(2 + Cos[n])/n], n, {}, False, False, {}},
(* (-1)^n/n: not one-signed => inapplicable.  Leibniz: converges. *)
{"ermakoff-39", "ErmakoffTest", Hold[(-1)^n/n], n, {}, True, False, {}},
(* n: increasing => inapplicable.  Divergent. *)
{"ermakoff-40", "ErmakoffTest", Hold[n], n, {}, False, False, {}},
(* Log[n]: increasing => inapplicable.  Divergent. *)
{"ermakoff-41", "ErmakoffTest", Hold[Log[n]], n, {}, False, False, {}},
(* (-1)^n/n^2: not one-signed => inapplicable.  Absolutely convergent. *)
{"ermakoff-42", "ErmakoffTest", Hold[(-1)^n/n^2], n, {}, True, False, {}},
(* 1/n^p under p > 1: ratio -> 0: converges. *)
{"ermakoff-43", "ErmakoffTest", Hold[1/n^p], n, {Assumptions -> p > 1}, True, True, {{p -> 2}, {p -> 3/2}}},
(* 1/n^p under 0 < p < 1: ratio -> Infinity: diverges. *)
{"ermakoff-44", "ErmakoffTest", Hold[1/n^p], n, {Assumptions -> 0 < p < 1}, False, True, {{p -> 1/2}, {p -> 1/10}}},
(* E^(-a Sqrt[x]), a > 0: ratio = E^(x - a E^(x/2) + a Sqrt[x]) -> 0: converges. *)
{"ermakoff-45", "ErmakoffTest", Hold[E^(-a Sqrt[n])], n, {Assumptions -> a > 0}, True, True, {{a -> 1}, {a -> 1/10}}},
(* an unknown suboption => unevaluated.  1/n^2 converges. *)
{"ermakoff-46", {"ErmakoffTest", "Foo" -> 1}, Hold[1/n^2], n, {}, True, False, {}},
(* 1/(x L^2 L2^q), q real: E^x f(E^x) = 1/(x^2 L^q), ratio = L^2 L2^q/(x L^q) -> 0 for every q: converges. *)
{"ermakoff-47", "ErmakoffTest", Hold[1/(n Log[n]^2 Log[Log[n]]^q)], n, {Assumptions -> Element[q, Reals]}, True, True, {{q -> 0}, {q -> 3}, {q -> -3}}},
(* L2^q/(x L) = 1/(x L L2^(-q)): ratio = L^(1 + q) L2^(-q): 0 (q < -1), Infinity (q > -1), L2 (q = -1).  Truth q < -1. *)
{"ermakoff-48", "ErmakoffTest", Hold[Log[Log[n]]^q/(n Log[n])], n, {Assumptions -> Element[q, Reals]}, q < -1, True, {{q -> -2}, {q -> -1}, {q -> 0}, {q -> -3/2}}},
(* 1/(n^2 - 1) from n = 2: every term defined, decreasing; ratio ~ x^2 E^(-x) -> 0: converges. *)
{"ermakoff-49", "ErmakoffTest", Hold[1/(n^2 - 1)], {n, 2, Infinity}, {}, True, True, {}},
(* 1/(n L^2) from n = 2: converges (ermakoff-03). *)
{"ermakoff-50", "ErmakoffTest", Hold[1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, True, {}},
(* x^5 E^(-Sqrt[x]): eventually decreasing (x > 100); ratio -> 0: converges. *)
{"ermakoff-51", "ErmakoffTest", Hold[n^5 E^(-Sqrt[n])], n, {}, True, True, {}},
(* x^(-p) E^(-x), p real: eventually decreasing for every p; ratio = E^(x - E^x + x) x^p E^(-p x)... -> 0: converges. *)
{"ermakoff-52", "ErmakoffTest", Hold[E^(-n)/n^p], n, {Assumptions -> Element[p, Reals]}, True, True, {{p -> -3}, {p -> 0}, {p -> 2}}}
}
