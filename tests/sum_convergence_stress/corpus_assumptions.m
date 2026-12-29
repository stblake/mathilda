(* tests/sum_convergence_stress/corpus_assumptions.m

   Stress records for the Assumptions behaviour of SumConvergence.  Record
   format and grading: tests/sum_convergence_stress/prelude.m.

   Semantics tested (docs/spec/builtins/calculus.md): with Assumptions -> A
   the answer C satisfies "for every parameter value allowed by A, the series
   converges iff C holds", simplified relative to A: True when it converges
   for every value A allows, False when it diverges for every such value,
   otherwise the residual condition.  Every record's assumptions change the
   answer, collapse a branch, or are needed to decide it.  The points of a
   record all satisfy its assumptions (points outside A are meaningless) and
   sit on every boundary inside A.  Contradictory assumptions (no parameter
   value satisfies them) have truth Open and applies False: the input must
   stay unevaluated.  Assumptions on a symbol absent from the term leave the
   unconditional answer.

   Tools used in the derivations: the p-test and Bertrand's log scale
   (integral test / condensation), the ratio test, Gauss's test
   (a_n/a_(n+1) = 1 + h/n + O(n^-2): converges iff h > 1), Stirling,
   Dirichlet (bounded partial sums times a bounded-variation amplitude
   tending to 0), Leibniz, Euler-Maclaurin, termination of hypergeometric
   terms, poles of the summand on the summation range, and the term test.
   None of the truths was read off Mathilda. *)
{
(* ===================== 1. exponent thresholds ===================== *)
(* p-test: converges iff p > 1; inside 0 < p < 2 that is the residual p > 1. *)
{"asm-001", Automatic, Hold[1/n^p], n, {Assumptions -> 0 < p < 2}, p > 1, True, {{p -> 1/100}, {p -> 1/2}, {p -> 1}, {p -> 101/100}, {p -> 3/2}, {p -> 199/100}}},
(* p-test: every p > 1 converges. *)
{"asm-002", Automatic, Hold[1/n^p], n, {Assumptions -> p > 1}, True, True, {{p -> 101/100}, {p -> 2}, {p -> 5}}},
(* p == 1: the harmonic series. *)
{"asm-003", Automatic, Hold[1/n^p], n, {Assumptions -> p == 1}, False, True, {{p -> 1}}},
(* p = 1, q < -1: Int du/u^(-q) (u = Log x) converges (Bertrand). *)
{"asm-004", Automatic, Hold[Log[n]^q/n^p], n, {Assumptions -> p == 1 && q < -1}, True, True, {{p -> 1, q -> -2}, {p -> 1, q -> -101/100}, {p -> 1, q -> -10}}},
(* p = 1, q >= -1: Int u^q du diverges (q = -1 gives Log Log). *)
{"asm-005", Automatic, Hold[Log[n]^q/n^p], n, {Assumptions -> p == 1 && -1 <= q}, False, True, {{p -> 1, q -> -1}, {p -> 1, q -> -1/2}, {p -> 1, q -> 0}, {p -> 1, q -> 5}}},
(* p = 1, q real: Bertrand, converges iff q < -1. *)
{"asm-006", Automatic, Hold[Log[n]^q/n^p], n, {Assumptions -> p == 1 && Element[q, Reals]}, q < -1, True, {{p -> 1, q -> -1}, {p -> 1, q -> -2}, {p -> 1, q -> -3/2}, {p -> 1, q -> 0}, {p -> 1, q -> 3}}},
(* p > 1: radius 1 and on |x| = 1 the term is O(n^-p), absolutely summable: closed disk. *)
{"asm-007", Automatic, Hold[x^n/n^p], n, {Assumptions -> p > 1}, Abs[x] <= 1, True, {{x -> 1, p -> 2}, {x -> -1, p -> 3/2}, {x -> I, p -> 101/100}, {x -> (3 + 4 I)/5, p -> 2}, {x -> 2, p -> 2}, {x -> 1/2, p -> 3}}},
(* 0 < p <= 1: |x| = 1, x != 1 Dirichlet (n^-p decreasing to 0); x = 1 is the p-series with p <= 1. *)
{"asm-008", Automatic, Hold[x^n/n^p], n, {Assumptions -> 0 < p <= 1}, Abs[x] <= 1 && x != 1, True, {{x -> 1, p -> 1}, {x -> 1, p -> 1/2}, {x -> -1, p -> 1/10}, {x -> I, p -> 1}, {x -> (3 - 4 I)/5, p -> 1/2}, {x -> 2, p -> 1/2}, {x -> 1/2, p -> 1}}},
(* p <= 0: on |x| = 1 the modulus n^-p >= 1 fails the term test; inside the disk the ratio test. *)
{"asm-009", Automatic, Hold[x^n/n^p], n, {Assumptions -> p <= 0}, Abs[x] < 1, True, {{x -> 1, p -> 0}, {x -> -1, p -> 0}, {x -> -1, p -> -1}, {x -> I, p -> -1/2}, {x -> 1/2, p -> -3}, {x -> 2, p -> 0}}},
(* Real p, q: p > 1 converges, p < 1 diverges; p = 1 is Bertrand: q < -1. *)
{"asm-010", Automatic, Hold[Log[n]^q/n^p], n, {Assumptions -> Element[p, Reals] && Element[q, Reals]}, p > 1 || (p == 1 && q < -1), True, {{p -> 1, q -> -1}, {p -> 1, q -> -2}, {p -> 1, q -> 0}, {p -> 2, q -> 5}, {p -> 101/100, q -> 3}, {p -> 1/2, q -> -10}}},
(* p >= 1: p = 1 is 1/(n Log n), divergent (Log Log); p > 1 converges. *)
{"asm-011", Automatic, Hold[1/(n^p Log[n])], n, {Assumptions -> p >= 1}, p > 1, True, {{p -> 1}, {p -> 101/100}, {p -> 3/2}, {p -> 2}}},
(* Re p = 1, Im p != 0: Euler-Maclaurin reduces to Int u^q E^(-I Im[p] u) du, which converges iff u^q -> 0, i.e. Re q < 0 (at Re q = 0 the boundary term E^(I phi)/phi' has no limit). *)
{"asm-012", Automatic, Hold[Log[n]^q/n^p], n, {Assumptions -> Re[p] == 1 && Im[p] != 0}, Re[q] < 0, True, {{p -> 1 + I, q -> -1/2}, {p -> 1 + I, q -> 0}, {p -> 1 - 2 I, q -> -1 + I}, {p -> 1 + I, q -> I}, {p -> 1 + 3 I, q -> 1}}},
(* ===================== 2. reality / range of a base ===================== *)
(* x > 0: ratio test x < 1; x = 1 harmonic. *)
{"asm-013", Automatic, Hold[x^n/n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 99/100}, {x -> 1}, {x -> 2}}},
(* x < 0: x = -1 Leibniz; -1 < x < 0 ratio; x < -1 term grows. *)
{"asm-014", Automatic, Hold[x^n/n], n, {Assumptions -> x < 0}, x >= -1, True, {{x -> -1}, {x -> -1/2}, {x -> -101/100}, {x -> -2}}},
(* -1 < x < 1: inside the radius of convergence. *)
{"asm-015", Automatic, Hold[x^n/n], n, {Assumptions -> -1 < x < 1}, True, True, {{x -> -99/100}, {x -> 0}, {x -> 1/2}}},
(* |x| = 1: Dirichlet unless x = 1 (harmonic). *)
{"asm-016", Automatic, Hold[x^n/n], n, {Assumptions -> Abs[x] == 1}, x != 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> -I}, {x -> (3 + 4 I)/5}}},
(* |x| = 1, x != 1: partial sums of x^n bounded, n^(-1/2) decreasing to 0: Dirichlet. *)
{"asm-017", Automatic, Hold[x^n/Sqrt[n]], n, {Assumptions -> Abs[x] == 1 && x != 1}, True, True, {{x -> -1}, {x -> I}, {x -> (3 + 4 I)/5}}},
(* Real x: y = x - 2, Sum y^n/n converges iff -1 <= y < 1. *)
{"asm-018", Automatic, Hold[(x - 2)^n/n], n, {Assumptions -> Element[x, Reals]}, 1 <= x < 3, True, {{x -> 1}, {x -> 3}, {x -> 2}, {x -> 5/2}, {x -> 0}, {x -> 4}}},
(* Re x > 1 forces |x| > 1: the term grows. *)
{"asm-019", Automatic, Hold[x^n/n], n, {Assumptions -> Re[x] > 1}, False, True, {{x -> 2}, {x -> 101/100}, {x -> 3/2 + I}}},
(* Im x != 0 excludes x = 1: Abs[x] <= 1 (Dirichlet on the circle). *)
{"asm-020", Automatic, Hold[x^n/n], n, {Assumptions -> Im[x] != 0}, Abs[x] <= 1, True, {{x -> I}, {x -> -I}, {x -> (3 + 4 I)/5}, {x -> 1/2 + I/2}, {x -> 1 + I}, {x -> 2 I}}},
(* x > 0: (1/x)^n/n converges iff 1/x < 1. *)
{"asm-021", Automatic, Hold[x^(-n)/n], n, {Assumptions -> x > 0}, x > 1, True, {{x -> 1}, {x -> 101/100}, {x -> 2}, {x -> 1/2}}},
(* Real x: base E^x > 0; converges iff E^x < 1 (E^x = 1 harmonic). *)
{"asm-022", Automatic, Hold[E^(x n)/n], n, {Assumptions -> Element[x, Reals]}, x < 0, True, {{x -> 0}, {x -> -1}, {x -> -1/100}, {x -> 1}}},
(* Re x = 0: unimodular base E^x; Dirichlet unless E^x = 1, i.e. x in 2 Pi I Z. *)
{"asm-023", Automatic, Hold[E^(x n)/n], n, {Assumptions -> Re[x] == 0}, E^x != 1, True, {{x -> 0}, {x -> 2 Pi I}, {x -> -4 Pi I}, {x -> I}, {x -> Pi I}}},
(* |x| > 1: the term grows. *)
{"asm-024", Automatic, Hold[x^n/n^2], n, {Assumptions -> Abs[x] > 1}, False, True, {{x -> 2}, {x -> -101/100}, {x -> 2 I}}},
(* Real x: y = x^2 >= 0, Sum y^n/n converges iff y < 1. *)
{"asm-025", Automatic, Hold[x^(2 n)/n], n, {Assumptions -> Element[x, Reals]}, -1 < x < 1, True, {{x -> -1}, {x -> 1}, {x -> 0}, {x -> 1/2}, {x -> -2}}},
(* Abs[x] < 1/2: inside the radius 1 of a power series with polynomial coefficient. *)
{"asm-026", Automatic, Hold[n^3 x^n], n, {Assumptions -> Abs[x] < 1/2}, True, True, {{x -> 0}, {x -> 1/3}, {x -> -I/3}}},
(* ===================== 3. relations between parameters ===================== *)
(* x > y > 0: (x/y)^n with ratio > 1. *)
{"asm-027", Automatic, Hold[x^n/y^n], n, {Assumptions -> x > y > 0}, False, True, {{x -> 2, y -> 1}, {x -> 3/2, y -> 1/2}, {x -> 101/100, y -> 1}}},
(* y > x > 0: geometric with ratio x/y < 1. *)
{"asm-028", Automatic, Hold[x^n/y^n], n, {Assumptions -> y > x > 0}, True, True, {{x -> 1, y -> 2}, {x -> 1/2, y -> 3/2}, {x -> 1, y -> 101/100}}},
(* x, y > 0: Sum (x/y)^n/n converges iff x/y < 1. *)
{"asm-029", Automatic, Hold[x^n/(n y^n)], n, {Assumptions -> x > 0 && y > 0}, x < y, True, {{x -> 1, y -> 1}, {x -> 1, y -> 2}, {x -> 2, y -> 1}, {x -> 1/2, y -> 1/2}, {x -> 99/100, y -> 1}}},
(* a > b real: n^(b - a), p-test with exponent a - b > 0: converges iff a - b > 1. *)
{"asm-030", Automatic, Hold[n^b/n^a], n, {Assumptions -> a > b}, a > b + 1, True, {{a -> 2, b -> 0}, {a -> 1, b -> 0}, {a -> 3, b -> 2}, {a -> 3/2, b -> 1/4}, {a -> 1/2, b -> 0}}},
(* a < b - 2: n^(b - a) with b - a > 2, the term grows. *)
{"asm-031", Automatic, Hold[n^b/n^a], n, {Assumptions -> a < b - 2}, False, True, {{a -> 0, b -> 3}, {a -> -1, b -> 3/2}}},
(* p + q > 1: the p-series 1/n^(p+q) with real exponent > 1. *)
{"asm-032", Automatic, Hold[1/(n^p n^q)], n, {Assumptions -> p + q > 1}, True, True, {{p -> 1, q -> 1/2}, {p -> 3, q -> -1}, {p -> 0, q -> 2}}},
(* Real p, q: p-test on p + q. *)
{"asm-033", Automatic, Hold[1/(n^p n^q)], n, {Assumptions -> Element[p, Reals] && Element[q, Reals] && p > 0}, p + q > 1, True, {{p -> 1, q -> 0}, {p -> 1/2, q -> 1/2}, {p -> 1/2, q -> 1}, {p -> 2, q -> -1}, {p -> 3, q -> -1}}},
(* Gamma[n + a]/Gamma[n + b] ~ n^(a - b): b > a + 1 gives an exponent < -1. *)
{"asm-034", Automatic, Hold[Gamma[n + a]/Gamma[n + b]], n, {Assumptions -> b > a + 1}, True, True, {{a -> 0, b -> 2}, {a -> 1/2, b -> 3}, {a -> -1, b -> 1/2}}},
(* Real a < b: n^(a - b), converges iff b - a > 1. *)
{"asm-035", Automatic, Hold[Gamma[n + a]/Gamma[n + b]], n, {Assumptions -> Element[a, Reals] && b > a}, b > a + 1, True, {{a -> 0, b -> 2}, {a -> 0, b -> 1}, {a -> 1/2, b -> 3/2}, {a -> 0, b -> 3/2}, {a -> 1/2, b -> 1}}},
(* |x| = |y| != 0: |(x/y)^n| = 1, the term test fails. *)
{"asm-036", Automatic, Hold[x^n/y^n], n, {Assumptions -> Abs[x] == Abs[y] && y != 0}, False, True, {{x -> 1, y -> 1}, {x -> 1, y -> -1}, {x -> I, y -> 1}, {x -> 2, y -> 2 I}}},
(* |x/y| = 1: Dirichlet unless x/y = 1 (harmonic). *)
{"asm-037", Automatic, Hold[x^n/(n y^n)], n, {Assumptions -> Abs[x] == Abs[y] && y != 0}, x != y, True, {{x -> 1, y -> 1}, {x -> 2, y -> 2}, {x -> 1, y -> -1}, {x -> I, y -> 1}, {x -> 2, y -> 2 I}}},
(* a, b > 0: Gauss, a_n/a_(n+1) = (n + b)/(n + a) = 1 + (b - a)/n + O(n^-2): converges iff b - a > 1. *)
{"asm-038", Automatic, Hold[Pochhammer[a, n]/Pochhammer[b, n]], n, {Assumptions -> a > 0 && b > a}, b > a + 1, True, {{a -> 1, b -> 3}, {a -> 1, b -> 2}, {a -> 1/2, b -> 3/2}, {a -> 1, b -> 5/2}, {a -> 2, b -> 9/4}}},
(* x > y > 0: positive terms dominated by x^n/n; converges iff x < 1. *)
{"asm-039", Automatic, Hold[(x^n + y^n)/n], n, {Assumptions -> x > y > 0}, x < 1, True, {{x -> 1/2, y -> 1/4}, {x -> 1, y -> 1/2}, {x -> 1, y -> 99/100}, {x -> 2, y -> 1}, {x -> 99/100, y -> 1/2}}},
(* a > b > 0: n^a - n^b ~ n^a, so the term ~ n^-a: converges iff a > 1. *)
{"asm-040", Automatic, Hold[1/(n^a - n^b)], n, {Assumptions -> a > b > 0}, a > 1, True, {{a -> 2, b -> 1}, {a -> 1, b -> 1/2}, {a -> 3/2, b -> 1}, {a -> 1/2, b -> 1/4}, {a -> 101/100, b -> 1}}},
(* ===================== 4. integer / parity ===================== *)
(* k integer: (-1)^(k n) = ((-1)^k)^n: k odd is Leibniz, k even harmonic. *)
{"asm-041", Automatic, Hold[(-1)^(k n)/n], n, {Assumptions -> Element[k, Integers]}, Element[(k - 1)/2, Integers], True, {{k -> 0}, {k -> 1}, {k -> 2}, {k -> -1}, {k -> 3}, {k -> -2}}},
(* k odd: alternating harmonic. *)
{"asm-042", Automatic, Hold[(-1)^(k n)/n], n, {Assumptions -> Element[(k - 1)/2, Integers]}, True, True, {{k -> 1}, {k -> -1}, {k -> 3}}},
(* a integer: Cos[Pi a n] = (-1)^(a n): a odd Leibniz, a even harmonic. *)
{"asm-043", Automatic, Hold[Cos[Pi a n]/n], n, {Assumptions -> Element[a, Integers]}, Element[(a - 1)/2, Integers], True, {{a -> 0}, {a -> 1}, {a -> 2}, {a -> -1}, {a -> -2}, {a -> 3}}},
(* a real: Dirichlet unless E^(I Pi a) = 1, i.e. a an even integer (then 1/n). *)
{"asm-044", Automatic, Hold[Cos[Pi a n]/n], n, {Assumptions -> Element[a, Reals]}, NotElement[a/2, Integers], True, {{a -> 0}, {a -> 2}, {a -> -2}, {a -> 1}, {a -> 1/2}, {a -> 1/3}}},
(* a integer: E^(2 Pi I a n) = 1, the harmonic series. *)
{"asm-045", Automatic, Hold[E^(2 Pi I a n)/n], n, {Assumptions -> Element[a, Integers]}, False, True, {{a -> 0}, {a -> 1}, {a -> -3}}},
(* a rational, not an integer: unimodular base != 1, Dirichlet. *)
{"asm-046", Automatic, Hold[E^(2 Pi I a n)/n], n, {Assumptions -> Element[a, Rationals] && NotElement[a, Integers]}, True, True, {{a -> 1/2}, {a -> 1/3}, {a -> -5/4}}},
(* a real: base E^(2 Pi I a) unimodular; converges iff it is not 1, i.e. a not an integer. *)
{"asm-047", Automatic, Hold[E^(2 Pi I a n)/n], n, {Assumptions -> Element[a, Reals]}, NotElement[a, Integers], True, {{a -> 0}, {a -> 1}, {a -> -2}, {a -> 1/2}, {a -> Sqrt[2]}}},
(* a integer: a <= 0 terminates (or vanishes); a >= 1 gives Binomial[n + a - 1, n] >= 1. *)
{"asm-048", Automatic, Hold[Pochhammer[a, n]/n!], n, {Assumptions -> Element[a, Integers]}, a <= 0, True, {{a -> -2}, {a -> -1}, {a -> 0}, {a -> 1}, {a -> 2}}},
(* a > 0: Gauss, a_n/a_(n+1) = (n + 1)/(n + a) = 1 + (1 - a)/n + ...: h = 1 - a < 1. *)
{"asm-049", Automatic, Hold[Pochhammer[a, n]/n!], n, {Assumptions -> a > 0}, False, True, {{a -> 1/2}, {a -> 1}, {a -> 3}}},
(* a real: term ~ n^(a-1)/Gamma[a] converges iff a < 0; a = 0 gives zero terms; a > 0 diverges. *)
{"asm-050", Automatic, Hold[Pochhammer[a, n]/n!], n, {Assumptions -> Element[a, Reals]}, a <= 0, True, {{a -> -1}, {a -> -1/2}, {a -> 0}, {a -> 1/2}, {a -> 1}}},
(* a integer: a >= 0 terminates; a < 0 gives |Binomial[a, n]| = Binomial[n - a - 1, n] >= 1. *)
{"asm-051", Automatic, Hold[Binomial[a, n]], n, {Assumptions -> Element[a, Integers]}, a >= 0, True, {{a -> -2}, {a -> -1}, {a -> 0}, {a -> 1}, {a -> 5}}},
(* a <= -1: |Binomial[a, n]| ~ n^(-a-1)/|Gamma[-a]| does not tend to 0 (a = -1: (-1)^n; negative integers: polynomial growth). *)
{"asm-052", Automatic, Hold[Binomial[a, n]], n, {Assumptions -> a <= -1}, False, True, {{a -> -1}, {a -> -3/2}, {a -> -2}}},
(* a a negative integer: Pochhammer[a, n] = 0 for n > -a, so the series is finite for every x. *)
{"asm-053", Automatic, Hold[Pochhammer[a, n] x^n/n!], n, {Assumptions -> Element[a, Integers] && a < 0}, True, True, {{a -> -1, x -> 5}, {a -> -3, x -> -2}, {a -> -2, x -> 1}, {a -> -1, x -> I}}},
(* a integer: Gamma[n]/Gamma[n + a] ~ n^-a (a negative: a polynomial in n): converges iff a > 1. *)
{"asm-054", Automatic, Hold[Gamma[n]/Gamma[n + a]], n, {Assumptions -> Element[a, Integers]}, a > 1, True, {{a -> -1}, {a -> 0}, {a -> 1}, {a -> 2}, {a -> 3}}},
(* a integer: Sin[Pi a n] = 0, every term vanishes. *)
{"asm-055", Automatic, Hold[Sin[Pi a n]/n], n, {Assumptions -> Element[a, Integers]}, True, True, {{a -> 0}, {a -> 1}, {a -> -2}}},
(* a real: a even gives zero terms; otherwise E^(I Pi a) != 1 and Dirichlet with 1/n.  Converges for every real a. *)
{"asm-056", Automatic, Hold[Sin[Pi a n]/n], n, {Assumptions -> Element[a, Reals]}, True, True, {{a -> 0}, {a -> 1}, {a -> 2}, {a -> 1/2}, {a -> Sqrt[2]}}},
(* ===================== 5. interval forms (definedness) ===================== *)
(* a a positive integer: the term at n = a is undefined. *)
{"asm-057", Automatic, Hold[1/(n - a)^2], {n, 1, Infinity}, {Assumptions -> Element[a, Integers] && a > 0}, False, True, {{a -> 1}, {a -> 2}, {a -> 7}}},
(* a not an integer: every term defined, tail ~ 1/n^2. *)
{"asm-058", Automatic, Hold[1/(n - a)^2], {n, 1, Infinity}, {Assumptions -> NotElement[a, Integers]}, True, True, {{a -> 1/2}, {a -> -3/2}, {a -> Sqrt[2]}, {a -> I}}},
(* a < 1: n - a > 0 for every n >= 1, tail ~ 1/n^2. *)
{"asm-059", Automatic, Hold[1/(n - a)^2], {n, 1, Infinity}, {Assumptions -> a < 1}, True, True, {{a -> 0}, {a -> 1/2}, {a -> -1}, {a -> -5}}},
(* a real: undefined iff a is an integer >= 1. *)
{"asm-060", Automatic, Hold[1/(n - a)^2], {n, 1, Infinity}, {Assumptions -> Element[a, Reals]}, NotElement[a, Integers] || a < 1, True, {{a -> 0}, {a -> 1}, {a -> 3}, {a -> 1/2}, {a -> 5/2}, {a -> -2}}},
(* a/3 integer: a is an integer, so the term at n = a is undefined. *)
{"asm-061", Automatic, Hold[1/(n - a)^2], {n, -Infinity, Infinity}, {Assumptions -> Element[a/3, Integers]}, False, True, {{a -> 0}, {a -> 3}, {a -> -6}}},
(* a real, both tails ~ 1/n^2: defined iff a is not an integer. *)
{"asm-062", Automatic, Hold[1/(n - a)^2], {n, -Infinity, Infinity}, {Assumptions -> Element[a, Reals]}, NotElement[a, Integers], True, {{a -> 0}, {a -> 1}, {a -> -3}, {a -> 1/2}, {a -> -3/2}}},
(* a real: (n - a)^2 + 1 >= 1, both tails ~ 1/n^2. *)
{"asm-063", Automatic, Hold[1/((n - a)^2 + 1)], {n, -Infinity, Infinity}, {Assumptions -> Element[a, Reals]}, True, True, {{a -> 0}, {a -> 1/2}, {a -> 1}}},
(* a integer: n^2 = a^2 at n = |a| >= 1 unless a = 0 (then 1/n^2). *)
{"asm-064", Automatic, Hold[1/(n^2 - a^2)], {n, 1, Infinity}, {Assumptions -> Element[a, Integers]}, a == 0, True, {{a -> 0}, {a -> 1}, {a -> -1}, {a -> 2}}},
(* 0 < a < 1: no pole at a positive integer, tail ~ 1/n^2. *)
{"asm-065", Automatic, Hold[1/(n^2 - a^2)], {n, 1, Infinity}, {Assumptions -> 0 < a < 1}, True, True, {{a -> 1/3}, {a -> 1/2}, {a -> 99/100}}},
(* a real: n^2 + a = 0 at an integer n >= 1 iff a = -k^2, k >= 1. *)
{"asm-066", Automatic, Hold[1/(n^2 + a)], {n, 1, Infinity}, {Assumptions -> Element[a, Reals]}, a >= 0 || NotElement[Sqrt[-a], Integers], True, {{a -> -1}, {a -> -4}, {a -> -2}, {a -> 0}, {a -> 1}}},
(* a a nonpositive integer: n - a >= 1 on the range, Leibniz. *)
{"asm-067", Automatic, Hold[(-1)^n/(n - a)], {n, 1, Infinity}, {Assumptions -> Element[a, Integers] && a <= 0}, True, True, {{a -> 0}, {a -> -1}, {a -> -5}}},
(* a integer: undefined at n = a when a >= 1; otherwise Leibniz. *)
{"asm-068", Automatic, Hold[(-1)^n/(n - a)], {n, 1, Infinity}, {Assumptions -> Element[a, Integers]}, a <= 0, True, {{a -> 0}, {a -> 1}, {a -> 2}, {a -> -3}}},
(* a integer: undefined iff a >= 5 (the range starts at 5). *)
{"asm-069", Automatic, Hold[1/(n - a)^2], {n, 5, Infinity}, {Assumptions -> Element[a, Integers]}, a < 5, True, {{a -> 4}, {a -> 5}, {a -> 6}, {a -> 0}, {a -> -2}}},
(* 0 < a < 1: never an integer, both tails ~ 1/n^2. *)
{"asm-070", Automatic, Hold[1/(n - a)^2], {n, -Infinity, Infinity}, {Assumptions -> 0 < a < 1}, True, True, {{a -> 1/3}, {a -> 1/2}}},
(* ===================== 6. assumptions that remove a branch ===================== *)
(* c > 0: E^(-c n^2) decays faster than any geometric series. *)
{"asm-071", Automatic, Hold[Exp[-c n^2]/n], n, {Assumptions -> c > 0}, True, True, {{c -> 1/100}, {c -> 1}}},
(* Re c > 0: |E^(-c n^2)| = E^(-Re[c] n^2). *)
{"asm-072", Automatic, Hold[Exp[-c n^2]/n], n, {Assumptions -> Re[c] > 0}, True, True, {{c -> 1}, {c -> 1 + I}, {c -> 1/2 - 3 I}}},
(* c < 0: the term grows like E^(|c| n^2). *)
{"asm-073", Automatic, Hold[Exp[-c n^2]/n], n, {Assumptions -> c < 0}, False, True, {{c -> -1}, {c -> -1/100}}},
(* c real: c > 0 converges, c = 0 harmonic, c < 0 grows.  (The Weyl branch Re c = 0, Im c != 0 is removed by reality.) *)
{"asm-074", Automatic, Hold[Exp[-c n^2]/n], n, {Assumptions -> Element[c, Reals]}, c > 0, True, {{c -> -1}, {c -> 0}, {c -> 1/100}, {c -> 1}}},
(* Re c < 0: |term| = E^(-Re[c] n^2)/n grows. *)
{"asm-075", Automatic, Hold[Exp[-c n^2]/n], n, {Assumptions -> Re[c] < 0}, False, True, {{c -> -1}, {c -> -1 + I}}},
(* x real, p > 0: x in Pi Z gives zero terms; otherwise Dirichlet (Sin[n x] bounded partial sums, n^-p decreasing to 0). *)
{"asm-076", Automatic, Hold[Sin[n x]/n^p], n, {Assumptions -> Element[x, Reals] && p > 0}, True, True, {{x -> 1, p -> 1/2}, {x -> Pi, p -> 1/10}, {x -> 0, p -> 1}, {x -> 2, p -> 3}}},
(* x real, p <= 0: off Pi Z, Sin[n x] does not tend to 0 and |n^-p| >= 1 (term test); on Pi Z the terms vanish. *)
{"asm-077", Automatic, Hold[Sin[n x]/n^p], n, {Assumptions -> Element[x, Reals] && p <= 0}, Element[x/Pi, Integers], True, {{x -> 0, p -> 0}, {x -> Pi, p -> -1}, {x -> 2 Pi, p -> -3}, {x -> 1, p -> 0}, {x -> 1/2, p -> -1/2}}},
(* Im x > 0: |E^(I x n)| = E^(-Im[x] n), geometric decay. *)
{"asm-078", Automatic, Hold[E^(I x n)/n], n, {Assumptions -> Im[x] > 0}, True, True, {{x -> I}, {x -> 1 + I}, {x -> -2 + I/3}}},
(* Im x < 0: the term grows exponentially. *)
{"asm-079", Automatic, Hold[E^(I x n)/n], n, {Assumptions -> Im[x] < 0}, False, True, {{x -> -I}, {x -> 1 - I}, {x -> -I/3}}},
(* x real: unimodular base E^(I x); Dirichlet unless x in 2 Pi Z. *)
{"asm-080", Automatic, Hold[E^(I x n)/n], n, {Assumptions -> Element[x, Reals]}, NotElement[x/(2 Pi), Integers], True, {{x -> 0}, {x -> 2 Pi}, {x -> -4 Pi}, {x -> Pi}, {x -> 1}}},
(* Im x != 0: |Sin[n x]| ~ E^(n |Im x|)/2 grows. *)
{"asm-081", Automatic, Hold[Sin[n x]/n], n, {Assumptions -> Im[x] != 0}, False, True, {{x -> I}, {x -> 1 + I}, {x -> -I/2}}},
(* x real: |Cos[n x]/n^2| <= 1/n^2. *)
{"asm-082", Automatic, Hold[Cos[n x]/n^2], n, {Assumptions -> Element[x, Reals]}, True, True, {{x -> 0}, {x -> 1}, {x -> Pi}}},
(* c > 0: E^(-c n) beats every power n^-p, whatever complex p. *)
{"asm-083", Automatic, Hold[E^(-c n)/n^p], n, {Assumptions -> c > 0}, True, True, {{c -> 1, p -> -5}, {c -> 1/10, p -> I}, {c -> 2, p -> 0}}},
(* c real: c > 0 decays faster than any power; c = 0 term 1; c < 0 grows. *)
{"asm-084", Automatic, Hold[Exp[-c Sqrt[n]]], n, {Assumptions -> Element[c, Reals]}, c > 0, True, {{c -> -1}, {c -> 0}, {c -> 1/100}, {c -> 1}}},
(* ===================== 7. assumptions inside named Methods ===================== *)
(* Raabe: R = lim n ((1 + 1/n)^p - 1) = p; conclusive off p = 1, completed (harmonic, diverges). *)
{"asm-085", "RaabeTest", Hold[1/n^p], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 3/2}, {p -> 2}}},
(* x > 0 grants one-signedness.  R = lim n ((1 + 1/n)^2/x - 1): +Infinity (x < 1), -Infinity (x > 1), 2 (x = 1). *)
{"asm-086", "RaabeTest", Hold[x^n/n^2], n, {Assumptions -> x > 0}, x <= 1, True, {{x -> 1/2}, {x -> 1}, {x -> 101/100}, {x -> 2}}},
(* No assumption on x: the terms are not of one sign, Raabe does not apply (unevaluated).  Truth: closed unit disk. *)
{"asm-087", "RaabeTest", Hold[x^n/n^2], n, {Assumptions -> True}, Abs[x] <= 1, False, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 2}, {x -> 1/2}}},
(* x < 0: alternating terms, not one-signed: Raabe does not apply.  Truth x >= -1. *)
{"asm-088", "RaabeTest", Hold[x^n/n^2], n, {Assumptions -> x < 0}, x >= -1, False, {{x -> -1}, {x -> -1/2}, {x -> -2}}},
(* a, b > 0: positive terms; a_n/a_(n+1) = (n + b)/(n + a) = 1 + (b - a)/n + O(n^-2): Gauss h = b - a, conclusive everywhere. *)
{"asm-089", "GaussTest", Hold[Pochhammer[a, n]/Pochhammer[b, n]], n, {Assumptions -> a > 0 && b > 0}, b - a > 1, True, {{a -> 1, b -> 3}, {a -> 1, b -> 2}, {a -> 1/2, b -> 2}, {a -> 2, b -> 1}, {a -> 1, b -> 5/2}}},
(* p real: a_n/a_(n+1) = (2n + 2)/(2n + 1) (1 + 1/n)^p = 1 + (p + 1/2)/n + O(n^-2): h = p + 1/2. *)
{"asm-090", "GaussTest", Hold[Binomial[2 n, n]/(4^n n^p)], n, {Assumptions -> Element[p, Reals]}, p > 1/2, True, {{p -> 1/2}, {p -> 1}, {p -> 3/4}, {p -> 0}, {p -> -1}}},
(* a > 0: positive terms, a_n/a_(n+1) = (n + 1)/(n + a): h = 1 - a < 1 for every allowed a: diverges. *)
{"asm-091", "GaussTest", Hold[Pochhammer[a, n]/n!], n, {Assumptions -> a > 0}, False, True, {{a -> 1/2}, {a -> 1}, {a -> 3}}},
(* q real: B_0 = 1 + q/Log[n] + ..., B_1 -> q; conclusive off q = 1, completed (1/(n Log n) diverges). *)
{"asm-092", {"BertrandTest", "Depth" -> 1}, Hold[1/(n Log[n]^q)], n, {Assumptions -> Element[q, Reals]}, q > 1, True, {{q -> 0}, {q -> 1}, {q -> 3/2}, {q -> 2}}},
(* p = 1 and q > 0: the same statistic B_1 -> q. *)
{"asm-093", {"BertrandTest", "Depth" -> 1}, Hold[1/(n^p Log[n]^q)], n, {Assumptions -> p == 1 && q > 0}, q > 1, True, {{p -> 1, q -> 1/2}, {p -> 1, q -> 1}, {p -> 1, q -> 2}}},
(* q > 0: B_2 -> q (De Morgan's hierarchy); q = 1 completed: Log Log Log diverges. *)
{"asm-094", {"BertrandTest", "Depth" -> 2}, Hold[1/(n Log[n] Log[Log[n]]^q)], n, {Assumptions -> q > 0}, q > 1, True, {{q -> 1/2}, {q -> 1}, {q -> 2}}},
(* p > 0: positive, decreasing; Int dx/(x Log[x]^p) = Int du/u^p converges iff p > 1. *)
{"asm-095", "IntegralTest", Hold[1/(n Log[n]^p)], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 1/2}, {p -> 1}, {p -> 2}}},
(* x > 0: x^t positive and monotone; Int x^t dt converges iff Log[x] < 0. *)
{"asm-096", "IntegralTest", Hold[x^n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}}},
(* x, y > 0: ratio x/y; conclusive off x = y, where the term is 1 (completed: diverges). *)
{"asm-097", "RatioTest", Hold[x^n/y^n], n, {Assumptions -> x > 0 && y > 0}, x < y, True, {{x -> 1, y -> 2}, {x -> 1, y -> 1}, {x -> 2, y -> 1}, {x -> 1/2, y -> 1/2}}},
(* x != 0: ratio (n + 1) |x| -> Infinity: diverges for every allowed x (without the assumption the answer is x == 0). *)
{"asm-098", "RatioTest", Hold[n! x^n], n, {Assumptions -> x != 0}, False, True, {{x -> 1}, {x -> -1/2}, {x -> I}}},
(* 0 < a < 2 Pi: a/(2 Pi) not an integer, Sin[a n] has bounded partial sums, 1/n decreases to 0. *)
{"asm-099", "DirichletTest", Hold[Sin[a n]/n], n, {Assumptions -> 0 < a < 2 Pi}, True, True, {{a -> 1}, {a -> Pi}, {a -> 6}}},
(* 0 < x < 2 Pi, p > 0: Cos[x n] bounded partial sums, n^-p decreasing to 0. *)
{"asm-100", "DirichletTest", Hold[Cos[x n]/n^p], n, {Assumptions -> 0 < x < 2 Pi && p > 0}, True, True, {{x -> 1, p -> 1/2}, {x -> Pi, p -> 1}, {x -> 6, p -> 1/10}}},
(* p > 0: (-1)^n zero-mean periodic factor, n^-p decreasing to 0 (Leibniz). *)
{"asm-101", "DirichletTest", Hold[(-1)^n/n^p], n, {Assumptions -> p > 0}, True, True, {{p -> 1/10}, {p -> 1}, {p -> 3}}},
(* ===================== 8. multiple sums ===================== *)
(* 0 < |a| < 1: absolute convergence of Sum |a|^n Sum |b|^m, the first factor positive and finite: iff |b| < 1 (b = 0 gives zero terms, also covered). *)
{"asm-102", Automatic, Hold[a^n b^m], {n, m}, {Assumptions -> 0 < Abs[a] < 1}, Abs[b] < 1, True, {{a -> 1/2, b -> 1}, {a -> -1/2, b -> -1}, {a -> 1/3, b -> 1/2}, {a -> I/2, b -> I}, {a -> 1/2, b -> 0}, {a -> 1/2, b -> 2}}},
(* |a| < 1: Sum |a|^n Sum 1/m^2 finite. *)
{"asm-103", Automatic, Hold[a^n/m^2], {n, m}, {Assumptions -> Abs[a] < 1}, True, True, {{a -> 0}, {a -> 1/2}, {a -> -1/2}, {a -> I/3}}},
(* Homogeneous degree 1 in d = 2 variables: converges iff p > 2. *)
{"asm-104", Automatic, Hold[1/(n + m)^p], {n, m}, {Assumptions -> p > 2}, True, True, {{p -> 201/100}, {p -> 5/2}, {p -> 3}}},
(* 1 < p < 3: residual p > 2. *)
{"asm-105", Automatic, Hold[1/(n + m)^p], {n, m}, {Assumptions -> 1 < p < 3}, p > 2, True, {{p -> 101/100}, {p -> 3/2}, {p -> 2}, {p -> 5/2}, {p -> 299/100}}},
(* p <= 2 real: q p = p <= d = 2: diverges. *)
{"asm-106", Automatic, Hold[1/(n + m)^p], {n, m}, {Assumptions -> p <= 2}, False, True, {{p -> 2}, {p -> 1}, {p -> 0}}},
(* s real: n^2 + m^2 homogeneous of degree 2 in 2 variables: 2 s > 2. *)
{"asm-107", Automatic, Hold[1/(n^2 + m^2)^s], {n, m}, {Assumptions -> Element[s, Reals]}, s > 1, True, {{s -> 1/2}, {s -> 1}, {s -> 3/2}, {s -> 2}}},
(* s > 0: sum of pure powers n^2 + m^4: converges iff s > 1/2 + 1/4. *)
{"asm-108", Automatic, Hold[1/(n^2 + m^4)^s], {n, m}, {Assumptions -> s > 0}, s > 3/4, True, {{s -> 1/2}, {s -> 3/4}, {s -> 4/5}, {s -> 1}}},
(* 0 < |x| < 1: absolute convergence of the product Sum |x|^n/n Sum |y|^m/m: iff |y| < 1 (the first factor finite and positive). *)
{"asm-109", Automatic, Hold[x^n y^m/(n m)], {n, m}, {Assumptions -> 0 < Abs[x] < 1}, Abs[y] < 1, True, {{x -> 1/2, y -> 1}, {x -> -1/2, y -> -1}, {x -> 1/2, y -> 1/2}, {x -> I/2, y -> 2}, {x -> 1/2, y -> I}}},
(* p > 1 and q real: separable, Sum 1/n^p finite, so iff q > 1. *)
{"asm-110", Automatic, Hold[1/(n^p m^q)], {n, m}, {Assumptions -> p > 1 && Element[q, Reals]}, q > 1, True, {{p -> 2, q -> 1}, {p -> 2, q -> 2}, {p -> 3/2, q -> 1/2}, {p -> 2, q -> 3/2}}},
(* a > 0, q > 0: separable, the geometric factor finite: iff q > 1. *)
{"asm-111", Automatic, Hold[E^(-a n)/m^q], {n, m}, {Assumptions -> a > 0 && q > 0}, q > 1, True, {{a -> 1, q -> 1/2}, {a -> 1, q -> 1}, {a -> 1/10, q -> 2}}},
(* ===================== 9. option forms and Assumptions -> True ===================== *)
(* No assumptions: Dirichlet on the unit circle except x = 1. *)
{"asm-112", Automatic, Hold[x^n/n], n, {Assumptions -> True}, Abs[x] <= 1 && x != 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 2}, {x -> 1/2}}},
(* No assumptions: |n^-p| = n^-Re[p] (p-test on Re p; Re p = 1 with Im p != 0 diverges, zeta has no finite limit there). *)
{"asm-113", Automatic, Hold[1/n^p], n, {Assumptions -> True}, Re[p] > 1, True, {{p -> 1}, {p -> 1 + I}, {p -> 2}, {p -> 1/2}, {p -> 3/2 - I}}},
(* No assumptions: non-real x grows exponentially; real x is Dirichlet (or zero terms). *)
{"asm-114", Automatic, Hold[Sin[n x]/n], n, {Assumptions -> True}, Im[x] == 0, True, {{x -> 0}, {x -> 1}, {x -> Pi}, {x -> I}, {x -> 1 + I}}},
(* Assuming[Element[x, Reals], ...] equivalent: every real x converges. *)
{"asm-115", Automatic, Hold[Sin[n x]/n], n, {Assumptions -> Element[x, Reals]}, True, True, {{x -> 0}, {x -> 1}, {x -> Pi}}},
(* x >= 1: x = 1 harmonic, x > 1 grows. *)
{"asm-116", Automatic, Hold[x^n/n], n, {Assumptions -> x >= 1}, False, True, {{x -> 1}, {x -> 2}}},
(* A list of assumptions is their conjunction: real x <= -1; converges only at x = -1 (Leibniz). *)
{"asm-117", Automatic, Hold[x^n/n], n, {Assumptions -> {Element[x, Reals], x <= -1}}, x == -1, True, {{x -> -1}, {x -> -101/100}, {x -> -3/2}, {x -> -2}}},
(* a a positive integer: Binomial[n + a - 1, n] >= 1. *)
{"asm-118", Automatic, Hold[Pochhammer[a, n]/n!], n, {Assumptions -> Element[a, Integers] && a > 0}, False, True, {{a -> 1}, {a -> 2}}},
(* q < -1: Bertrand, Int u^q du converges. *)
{"asm-119", Automatic, Hold[Log[n]^q/n], n, {Assumptions -> q < -1}, True, True, {{q -> -101/100}, {q -> -2}}},
(* q real: Bertrand, converges iff q < -1. *)
{"asm-120", Automatic, Hold[Log[n]^q/n], n, {Assumptions -> Element[q, Reals]}, q < -1, True, {{q -> -1}, {q -> -2}, {q -> -3/2}, {q -> 0}, {q -> 1}}},
(* No assumptions: Int du/u^p, converges iff Re[p] > 1. *)
{"asm-121", Automatic, Hold[1/(n Log[n]^p)], n, {Assumptions -> True}, Re[p] > 1, True, {{p -> 1}, {p -> 1 + I}, {p -> 2}, {p -> 1/2}}},
(* ===================== 10. contradictory and irrelevant assumptions ===================== *)
(* x > 1 && x < 0 is unsatisfiable. *)
{"asm-122", Automatic, Hold[x^n/n], n, {Assumptions -> x > 1 && x < 0}, Open, False, {}},
(* p > 2 && p < 1 is unsatisfiable. *)
{"asm-123", Automatic, Hold[1/n^p], n, {Assumptions -> p > 2 && p < 1}, Open, False, {}},
(* No integer lies strictly between 0 and 1. *)
{"asm-124", Automatic, Hold[1/n^p], n, {Assumptions -> Element[p, Integers] && 0 < p < 1}, Open, False, {}},
(* Abs[x] < 0 is unsatisfiable. *)
{"asm-125", Automatic, Hold[x^n/n], n, {Assumptions -> Abs[x] < 0}, Open, False, {}},
(* p == 1 && p == 2 is unsatisfiable. *)
{"asm-126", Automatic, Hold[1/n^p], n, {Assumptions -> p == 1 && p == 2}, Open, False, {}},
(* Assumption on q, absent from the term: the unconditional Re[p] > 1. *)
{"asm-127", Automatic, Hold[1/n^p], n, {Assumptions -> q > 0}, Re[p] > 1, True, {{p -> 1, q -> 1}, {p -> 2, q -> 1}, {p -> 1 + I, q -> 2}, {p -> 1/2, q -> 1/3}}},
(* Assumption on y only: the unconditional disk condition in x. *)
{"asm-128", Automatic, Hold[x^n/n], n, {Assumptions -> Element[y, Reals] && y > 3}, Abs[x] <= 1 && x != 1, True, {{x -> 1, y -> 4}, {x -> -1, y -> 4}, {x -> I, y -> 7/2}, {x -> 2, y -> 5}, {x -> 1/2, y -> 4}}},
(* Assumption on y only, parameter-free term: p-test. *)
{"asm-129", Automatic, Hold[1/n^2], n, {Assumptions -> Element[y, Integers]}, True, True, {}},
(* Assumption on y only: the unconditional Im[x] == 0. *)
{"asm-130", Automatic, Hold[Sin[n x]/n], n, {Assumptions -> Element[y, Integers]}, Im[x] == 0, True, {{x -> 0, y -> 1}, {x -> 1, y -> 0}, {x -> I, y -> 2}, {x -> 1 + I, y -> -1}}}
}
