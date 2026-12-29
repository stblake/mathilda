(* tests/sum_convergence_stress/corpus_ratio_family.m

   Stress records for the ratio family of SumConvergence's named methods:
   "RatioTest", "RootTest", "RaabeTest", "IntegralTest", "GaussTest".  Record
   format and grading: tests/sum_convergence_stress/prelude.m.

   applies = True iff the test's preconditions hold and its statistic is
   conclusive for at least one parameter value (the engine then completes the
   inconclusive region, so the expected answer is the exact condition);
   applies = False when a precondition fails (Raabe / Gauss / Integral need
   eventually real one-signed terms; Gauss needs q = a_n/a_(n+1) =
   1 + h/n + O(n^(-1-d)); Integral needs a monotone smooth term) or when the
   statistic is inconclusive (or has no limit) for every parameter value.
   truth is always the true convergence condition, derived by hand from the
   theorem named in the comment; none was read off Mathilda. *)
{
(* ======================================================================== *)
(*                                RatioTest                                 *)
(* ======================================================================== *)
(* L = lim (n/(n+1))^2 = 1 for every n: conclusive nowhere -> unevaluated.  Truth: p-series p = 2 converges. *)
{"ratio-01", "RatioTest", Hold[1/n^2], n, {}, True, False, {}},
(* L = 1: inconclusive, no parameter -> unevaluated.  Truth: harmonic series diverges. *)
{"ratio-02", "RatioTest", Hold[1/n], n, {}, False, False, {}},
(* L = lim 2/(n+1) = 0 < 1: converges (exponential series). *)
{"ratio-03", "RatioTest", Hold[2^n/n!], n, {}, True, True, {}},
(* L = lim (n+1)/2 = oo > 1: diverges (term -> oo). *)
{"ratio-04", "RatioTest", Hold[n!/2^n], n, {}, False, True, {}},
(* a_(n+1)/a_n = (1 + 1/n)^n -> E > 1: diverges. *)
{"ratio-05", "RatioTest", Hold[n^n/n!], n, {}, False, True, {}},
(* ratio = 1/(1 + 1/n)^n -> 1/E < 1: converges. *)
{"ratio-06", "RatioTest", Hold[n!/n^n], n, {}, True, True, {}},
(* ratio = 3/(1 + 1/n)^n -> 3/E > 1: diverges. *)
{"ratio-07", "RatioTest", Hold[3^n n!/n^n], n, {}, False, True, {}},
(* ratio = 2/(1 + 1/n)^n -> 2/E < 1: converges. *)
{"ratio-08", "RatioTest", Hold[2^n n!/n^n], n, {}, True, True, {}},
(* ratio = E/(1 + 1/n)^n -> 1 exactly: inconclusive, no parameter -> unevaluated.  Truth: Stirling, n! E^n/n^n ~ Sqrt[2 Pi n] -> oo, diverges. *)
{"ratio-09", "RatioTest", Hold[E^n n!/n^n], n, {}, False, False, {}},
(* ratio = (1 + 1/n)^n/E -> 1: inconclusive -> unevaluated.  Truth: Stirling, term ~ 1/Sqrt[2 Pi n], diverges. *)
{"ratio-10", "RatioTest", Hold[n^n/(n! E^n)], n, {}, False, False, {}},
(* ratio -> 1: unevaluated.  Truth: Stirling, term ~ 1/(Sqrt[2 Pi] n^(3/2)), converges. *)
{"ratio-11", "RatioTest", Hold[n^n/(n! E^n n)], n, {}, True, False, {}},
(* ratio = (2n+1)(2n+2)/(4 (n+1)^2) -> 1: unevaluated.  Truth: Binomial[2n,n]/4^n ~ 1/Sqrt[Pi n], diverges. *)
{"ratio-12", "RatioTest", Hold[Binomial[2 n, n]/4^n], n, {}, False, False, {}},
(* ratio -> 4/5 < 1: converges. *)
{"ratio-13", "RatioTest", Hold[Binomial[2 n, n]/5^n], n, {}, True, True, {}},
(* L = 4 |x|: conclusive off |x| = 1/4.  On |x| = 1/4: term = (Binomial[2n,n]/4^n) w^n with |w| = 1, amplitude ~ 1/Sqrt[Pi n] decreasing to 0 (ratio (2n+1)/(2n+2) < 1): Dirichlet converges iff w != 1; w = 1 diverges. *)
{"ratio-14", "RatioTest", Hold[Binomial[2 n, n] x^n], n, {}, Abs[x] <= 1/4 && x != 1/4, True, {{x -> 1/8}, {x -> 1/4}, {x -> -1/4}, {x -> I/4}, {x -> 1/2}}},
(* L = |x| (n^p ratio -> 1 for every complex p): conclusive off |x| = 1.  |x| = 1, x != 1: Dirichlet iff Re[p] > 0 (|term| = n^-Re[p] >= 1 otherwise; n^-p has bounded variation for Re p > 0).  x = 1: p-series, Re[p] > 1. *)
{"ratio-15", "RatioTest", Hold[x^n/n^p], n, {}, Abs[x] < 1 || (Abs[x] == 1 && ((x != 1 && Re[p] > 0) || (x == 1 && Re[p] > 1))), True, {{x -> 1/2, p -> -3}, {x -> 1, p -> 2}, {x -> 1, p -> 1}, {x -> -1, p -> 1/2}, {x -> -1, p -> 0}, {x -> 2, p -> 5}, {x -> I, p -> 1}, {x -> -1, p -> -1}}},
(* L = lim |x|/(n+1) = 0 for every x != 0 (x = 0: zero terms): converges for all x. *)
{"ratio-16", "RatioTest", Hold[x^n/n!], n, {}, True, True, {}},
(* L = lim (n+1) |x| = oo for x != 0: diverges; x = 0 gives zero terms (n >= 1), converges.  Conclusive on x != 0. *)
{"ratio-17", "RatioTest", Hold[n! x^n], n, {}, x == 0, True, {{x -> 0}, {x -> 1}, {x -> 1/100}, {x -> -1}}},
(* L = E |x|.  On |x| = 1/E: amplitude n^n/(n! E^n) ~ 1/Sqrt[2 Pi n], decreasing (ratio (1+1/n)^n/E < 1) to 0: Dirichlet converges iff x != 1/E; x = 1/E diverges. *)
{"ratio-18", "RatioTest", Hold[n^n x^n/n!], n, {}, Abs[x] <= 1/E && x != 1/E, True, {{x -> 1/4}, {x -> 1/E}, {x -> -1/E}, {x -> I/E}, {x -> 1/2}}},
(* Binomial[2n,n]/c^n: L = 4/|c|.  |c| = 4: amplitude ~ 1/Sqrt[Pi n] decreasing; Dirichlet iff c != 4.  (c = 0 is excluded by the disk.) *)
{"ratio-19", "RatioTest", Hold[(2 n)!/(n!^2 c^n)], n, {}, Abs[c] >= 4 && c != 4, True, {{c -> 5}, {c -> 4}, {c -> -4}, {c -> 4 I}, {c -> 3}}},
(* ratio = (3n+1)(3n+2)(3n+3)/((n+1)^3 c) -> 27/|c|.  |c| = 27: Stirling (3n)!/(n!^3 27^n) ~ Sqrt[3]/(2 Pi n), decreasing (ratio (3n+1)(3n+2)/(9 (n+1)^2) < 1): diverges at c = 27, Dirichlet converges at the other points of the circle. *)
{"ratio-20", "RatioTest", Hold[(3 n)!/(n!^3 c^n)], n, {}, Abs[c] >= 27 && c != 27, True, {{c -> 28}, {c -> 27}, {c -> -27}, {c -> 27 I}, {c -> 26}}},
(* Binomial[4n,2n]/c^n: ratio -> 16/|c|.  |c| = 16: amplitude ~ 1/Sqrt[2 Pi n], decreasing (ratio (16n^2+16n+3)/(16n^2+16n+4) < 1): diverges at c = 16, Dirichlet elsewhere on the circle. *)
{"ratio-21", "RatioTest", Hold[(4 n)!/((2 n)!^2 c^n)], n, {}, Abs[c] >= 16 && c != 16, True, {{c -> 17}, {c -> 16}, {c -> -16}, {c -> 16 I}, {c -> 15}}},
(* (b n)!/(n!^b c^n), b > 0: Stirling Gamma[b n + 1]/Gamma[n+1]^b ~ (b^b)^n Sqrt[2 Pi b n]/(2 Pi n)^(b/2), so term ~ K (b^b/c)^n n^((1-b)/2) and L = b^b/|c|.  |c| = b^b: c = b^b needs (1-b)/2 < -1 (b > 3); c != b^b needs amplitude -> 0, (1-b)/2 < 0 (b > 1), Dirichlet (Hardy-field amplitude is eventually monotone). *)
{"ratio-22", "RatioTest", Hold[Gamma[b n + 1]/(Gamma[n + 1]^b c^n)], n, {Assumptions -> b > 0}, Abs[c] > b^b || (Abs[c] == b^b && ((c != b^b && b > 1) || (c == b^b && b > 3))), True, {{b -> 2, c -> 5}, {b -> 2, c -> 4}, {b -> 2, c -> -4}, {b -> 4, c -> 256}, {b -> 1, c -> -1}, {b -> 3, c -> 27}, {b -> 2, c -> 3}}},
(* a_(n+1)/a_n = 2^(-1 - 2 (-1)^n) alternates 1/8 and 2: no limit (limsup 2 > 1, liminf 1/8 < 1), the test is inconclusive -> unevaluated.  Truth: 0 < term <= 2^(1-n), converges. *)
{"ratio-23", "RatioTest", Hold[2^(-n + (-1)^n)], n, {}, True, False, {}},
(* ratio alternates 1/9 (n even) and 1 (n odd): no limit, limsup = 1 -> inconclusive.  Truth: term <= 3/3^n, converges. *)
{"ratio-24", "RatioTest", Hold[(2 + (-1)^n)/3^n], n, {}, True, False, {}},
(* ratio alternates 1/6 (n even) and 3/2 (n odd): no limit -> inconclusive.  Truth: term <= 3/2^n, converges. *)
{"ratio-25", "RatioTest", Hold[(2 + (-1)^n)/2^n], n, {}, True, False, {}},
(* |ratio| -> 1: unevaluated.  Truth: Leibniz, converges. *)
{"ratio-26", "RatioTest", Hold[(-1)^n/n], n, {}, True, False, {}},
(* |ratio| -> 2 > 1: diverges. *)
{"ratio-27", "RatioTest", Hold[(-2)^n/n^3], n, {}, False, True, {}},
(* |ratio| = (n+1)/((2n+1)(2n+2)) -> 0: converges absolutely. *)
{"ratio-28", "RatioTest", Hold[(-1)^n n!/(2 n)!], n, {}, True, True, {}},
(* ratio -> 99/100 < 1 (the polynomial factor's ratio -> 1): converges. *)
{"ratio-29", "RatioTest", Hold[n^100 (99/100)^n], n, {}, True, True, {}},
(* ratio -> 101/100 > 1: diverges, however large the power of n. *)
{"ratio-30", "RatioTest", Hold[(101/100)^n/n^100], n, {}, False, True, {}},
(* ratio = |x|^2/((2n+1)(2n+2)) -> 0: converges for every x (Cosh series). *)
{"ratio-31", "RatioTest", Hold[x^(2 n)/(2 n)!], n, {}, True, True, {}},
(* Real x: L = |x|/3.  x = -3: alternating harmonic, converges; x = 3: harmonic, diverges. *)
{"ratio-32", "RatioTest", Hold[x^n/(n 3^n)], n, {Assumptions -> Element[x, Reals]}, -3 <= x < 3, True, {{x -> -3}, {x -> 3}, {x -> 0}, {x -> -4}, {x -> 5/2}}},
(* term = (-3 x^2)^n/n: L = 3 |x|^2.  On 3|x|^2 = 1 it is Sum w^n/n, |w| = 1, converging iff w != 1, i.e. -3 x^2 != 1, x != +-I/Sqrt[3]. *)
{"ratio-33", "RatioTest", Hold[(-3)^n x^(2 n)/n], n, {}, Abs[x] <= 1/Sqrt[3] && x != I/Sqrt[3] && x != -I/Sqrt[3], True, {{x -> 1/2}, {x -> 1/Sqrt[3]}, {x -> I/Sqrt[3]}, {x -> -I/Sqrt[3]}, {x -> 1}, {x -> I/2}}},
(* a > 0: Pochhammer[a,n]/n! ~ n^(a-1)/Gamma[a], ratio (n+a)/(n+1) -> 1, so L = |x|.  |x| = 1: x = 1 needs a - 1 < -1, impossible; x != 1 needs amplitude -> 0, a < 1 (it is then decreasing): Dirichlet. *)
{"ratio-34", "RatioTest", Hold[Pochhammer[a, n] x^n/n!], n, {Assumptions -> a > 0}, Abs[x] < 1 || (Abs[x] == 1 && x != 1 && a < 1), True, {{x -> 1/2, a -> 3}, {x -> -1, a -> 1/2}, {x -> -1, a -> 1}, {x -> 1, a -> 1/2}, {x -> 2, a -> 1/3}, {x -> I, a -> 2}, {x -> I, a -> 1/3}}},
(* Fibonacci[n] ~ GoldenRatio^n/Sqrt[5]: L = GoldenRatio |x|.  On |x| = 1/GoldenRatio = (Sqrt[5]-1)/2, |term| -> 1/Sqrt[5] != 0: diverges. *)
{"ratio-35", "RatioTest", Hold[Fibonacci[n] x^n], n, {}, Abs[x] < (Sqrt[5] - 1)/2, True, {{x -> 1/2}, {x -> 2/3}, {x -> (Sqrt[5] - 1)/2}, {x -> -(Sqrt[5] - 1)/2}, {x -> -1/2}}},
(* ratio Fibonacci[n]/Fibonacci[n+1] -> 1/GoldenRatio < 1: converges. *)
{"ratio-36", "RatioTest", Hold[1/Fibonacci[n]], n, {}, True, True, {}},
(* Prime[n+1]/Prime[n] -> 1 (prime number theorem), so L = 1/2 < 1: converges. *)
{"ratio-37", "RatioTest", Hold[Prime[n]/2^n], n, {}, True, True, {}},
(* H_(n+1)/H_n -> 1: L = |x|.  |x| = 1: |term| = H_n -> oo, diverges everywhere on the circle. *)
{"ratio-38", "RatioTest", Hold[HarmonicNumber[n] x^n], n, {}, Abs[x] < 1, True, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}}},
(* L = |x|.  |x| = 1: amplitude 1/H_n decreases to 0 -> Dirichlet for x != 1; x = 1: 1/H_n ~ 1/Log[n] >= 1/n eventually, diverges. *)
{"ratio-39", "RatioTest", Hold[x^n/HarmonicNumber[n]], n, {}, Abs[x] <= 1 && x != 1, True, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}}},
(* Same boundary structure with amplitude 1/Log[n] (decreasing to 0; at x = 1 it dominates 1/n). *)
{"ratio-40", "RatioTest", Hold[x^n/Log[n]], {n, 2, Infinity}, {}, Abs[x] <= 1 && x != 1, True, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}}},
(* g(n) = n^2 Log[1 + 1/n] = n - 1/2 + 1/(3n) + ...: g(n+1) - g(n) -> 1, so L = E |x|.  On |x| = 1/E: |term| = Exp[g(n) - n] -> E^(-1/2) != 0, diverges. *)
{"ratio-41", "RatioTest", Hold[(1 + 1/n)^(n^2) x^n], n, {}, Abs[x] < 1/E, True, {{x -> 1/3}, {x -> 1/E}, {x -> -1/E}, {x -> 1/2}, {x -> 1/4}}},
(* g(n) = n^2 Log[1 - 1/n] = -n - 1/2 - 1/(3n) - ...: ratio -> 1/E < 1, converges. *)
{"ratio-42", "RatioTest", Hold[(1 - 1/n)^(n^2)], n, {}, True, True, {}},
(* ratio (n + 1/2)/(n + 1) -> 1: unevaluated.  Truth: Pochhammer[1/2,n]/n! ~ 1/Sqrt[Pi n], diverges. *)
{"ratio-43", "RatioTest", Hold[Pochhammer[1/2, n]/n!], n, {}, False, False, {}},
(* |ratio| = |x|^(2n+1) -> 0 (|x| < 1), oo (|x| > 1), 1 (|x| = 1): conclusive off the circle.  |x| = 1: |term| = 1, diverges. *)
{"ratio-44", "RatioTest", Hold[x^(n^2)], n, {}, Abs[x] < 1, True, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}, {x -> I/2}}},
(* One-signed negative terms; ratio -> 0: converges. *)
{"ratio-45", "RatioTest", Hold[-3^n/n!], n, {}, True, True, {}},
(* |ratio| -> 4/3 > 1: diverges (term unbounded). *)
{"ratio-46", "RatioTest", Hold[(-1)^n 4^n/(n^2 3^n)], n, {}, False, True, {}},
(* Assumption x > 0 changes the answer: L = x; x = 1 harmonic diverges. *)
{"ratio-47", "RatioTest", Hold[x^n/n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 99/100}}},
(* Assumption x < 0: L = -x; x = -1 Leibniz converges. *)
{"ratio-48", "RatioTest", Hold[x^n/n], n, {Assumptions -> x < 0}, x >= -1, True, {{x -> -1}, {x -> -1/2}, {x -> -2}, {x -> -101/100}}},
(* Geometric: L = |a|/2; |a| = 2 has |term| = 1, diverges. *)
{"ratio-49", "RatioTest", Hold[(a/2)^n], n, {}, Abs[a] < 2, True, {{a -> 1}, {a -> 2}, {a -> -2}, {a -> 2 I}, {a -> 3}, {a -> I}}},
(* Real x: geometric in Sin[x], L = |Sin[x]|, conclusive where |Sin[x]| != 1; |Sin[x]| = 1 gives |term| = 1, diverges. *)
{"ratio-50", "RatioTest", Hold[Sin[x]^n], n, {Assumptions -> Element[x, Reals]}, Abs[Sin[x]] < 1, True, {{x -> 0}, {x -> Pi/2}, {x -> -Pi/2}, {x -> 1}, {x -> 3 Pi/2}}},
(* Exp[Log[n+1]^2 - Log[n]^2] -> 1, so L = 1/2 < 1: converges. *)
{"ratio-51", "RatioTest", Hold[n^Log[n]/2^n], n, {}, True, True, {}},
(* L = 2 > 1: diverges (2^n beats n^Log[n] = Exp[Log[n]^2]). *)
{"ratio-52", "RatioTest", Hold[2^n/n^Log[n]], n, {}, False, True, {}},
(* ratio (n+1)^2/((2n+1)(2n+2)) -> 1/4: converges. *)
{"ratio-53", "RatioTest", Hold[n!^2/(2 n)!], n, {}, True, True, {}},
(* L = |x|/27.  |x| = 27: Stirling n!^3 27^n/(3n)! ~ 2 Pi n/Sqrt[3] -> oo, diverges on the whole circle. *)
{"ratio-54", "RatioTest", Hold[n!^3 x^n/(3 n)!], n, {}, Abs[x] < 27, True, {{x -> 26}, {x -> 27}, {x -> -27}, {x -> 27 I}, {x -> 28}}},
(* Direction -> -1: the sum over n -> -Infinity; |a_(n-1)/a_n| = 1/2 < 1: converges. *)
{"ratio-55", "RatioTest", Hold[2^n], n, {Direction -> -1}, True, True, {}},
(* ======================================================================== *)
(*                                 RootTest                                 *)
(* ======================================================================== *)
(* |a_n|^(1/n) = (1 - 1/n)^n -> 1/E < 1: converges. *)
{"root-01", "RootTest", Hold[(1 - 1/n)^(n^2)], n, {}, True, True, {}},
(* root = (1 + 1/n)^n -> E > 1: diverges. *)
{"root-02", "RootTest", Hold[(1 + 1/n)^(n^2)], n, {}, False, True, {}},
(* root = (2n+3)/(5n-4) -> 2/5 < 1: converges. *)
{"root-03", "RootTest", Hold[((2 n + 3)/(5 n - 4))^n], n, {}, True, True, {}},
(* root -> 5/2 > 1: diverges. *)
{"root-04", "RootTest", Hold[((5 n - 4)/(2 n + 3))^n], n, {}, False, True, {}},
(* root = 1 - 1/n -> 1: conclusive nowhere -> unevaluated.  Truth: term -> 1/E != 0, diverges. *)
{"root-05", "RootTest", Hold[(1 - 1/n)^n], n, {}, False, False, {}},
(* root -> |x|/E.  |x| = E: |term| = Exp[n + n^2 Log[1 - 1/n]] -> E^(-1/2) != 0, diverges on the circle. *)
{"root-06", "RootTest", Hold[(1 - 1/n)^(n^2) x^n], n, {}, Abs[x] < E, True, {{x -> 2}, {x -> E}, {x -> -E}, {x -> I E}, {x -> 3}}},
(* root -> E |x|.  |x| = 1/E: |term| -> E^(-1/2), diverges. *)
{"root-07", "RootTest", Hold[(1 + 1/n)^(n^2) x^n], n, {}, Abs[x] < 1/E, True, {{x -> 1/3}, {x -> 1/E}, {x -> -1/E}, {x -> 1/2}}},
(* root = 2^(-1 + (-1)^n/n) -> 1/2 < 1 (the ratio test has no limit here): converges. *)
{"root-08", "RootTest", Hold[2^(-n + (-1)^n)], n, {}, True, True, {}},
(* root -> |x|.  |x| = 1, x != 1: needs n^p -> 0, Re[p] < 0 (bounded variation), else |term| >= 1; x = 1: Re[p] < -1. *)
{"root-09", "RootTest", Hold[n^p x^n], n, {}, Abs[x] < 1 || (Abs[x] == 1 && ((x != 1 && Re[p] < 0) || (x == 1 && Re[p] < -1))), True, {{x -> 1/2, p -> 3}, {x -> 1, p -> -2}, {x -> 1, p -> -1}, {x -> -1, p -> -1/2}, {x -> -1, p -> 0}, {x -> 2, p -> -5}, {x -> I, p -> -1}}},
(* root -> |x|; boundary completed: Dirichlet on |x| = 1, x != 1; harmonic at x = 1. *)
{"root-10", "RootTest", Hold[x^n/n], n, {}, Abs[x] <= 1 && x != 1, True, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}}},
(* root = n^(-2/n) -> 1: unevaluated.  Truth: p-series converges. *)
{"root-11", "RootTest", Hold[1/n^2], n, {}, True, False, {}},
(* root = n/n!^(1/n) -> E > 1: diverges. *)
{"root-12", "RootTest", Hold[n^n/n!], n, {}, False, True, {}},
(* root = 1/Log[n] -> 0: converges. *)
{"root-13", "RootTest", Hold[1/Log[n]^n], {n, 2, Infinity}, {}, True, True, {}},
(* root = Log[n]/n^(2/n) -> oo: diverges. *)
{"root-14", "RootTest", Hold[Log[n]^n/n^2], {n, 2, Infinity}, {}, False, True, {}},
(* root = Exp[-Log[n]^2/n] -> 1: unevaluated.  Truth: n^(-Log[n]) <= n^(-2) once Log[n] >= 2, converges. *)
{"root-15", "RootTest", Hold[1/n^Log[n]], n, {}, True, False, {}},
(* (n/(n+1))^(n^2) = (1 - 1/(n+1))^(n^2): root -> 1/E: converges. *)
{"root-16", "RootTest", Hold[(n/(n + 1))^(n^2)], n, {}, True, True, {}},
(* root = (1 + 1/n)^Sqrt[n] -> 1: unevaluated.  Truth: term = Exp[n^(3/2) Log[1 + 1/n]] ~ Exp[Sqrt[n]] -> oo, diverges. *)
{"root-17", "RootTest", Hold[((n + 1)/n)^(n^(3/2))], n, {}, False, False, {}},
(* root = (1 - 1/n)^Sqrt[n] -> 1: unevaluated.  Truth: term ~ Exp[-Sqrt[n] - 1/(2 Sqrt[n])], summable, converges. *)
{"root-18", "RootTest", Hold[(1 - 1/n)^(n^(3/2))], {n, 2, Infinity}, {}, True, False, {}},
(* root = (1 - 1/Sqrt[n])^n = Exp[n Log[1 - 1/Sqrt[n]]] ~ Exp[-Sqrt[n]] -> 0: converges. *)
{"root-19", "RootTest", Hold[(1 - 1/Sqrt[n])^(n^2)], {n, 2, Infinity}, {}, True, True, {}},
(* root = |a| n/(n+1) -> |a|.  |a| = 1: |term| = (n/(n+1))^n -> 1/E != 0, diverges. *)
{"root-20", "RootTest", Hold[(a n/(n + 1))^n], n, {}, Abs[a] < 1, True, {{a -> 1/2}, {a -> 1}, {a -> -1}, {a -> I}, {a -> 2}}},
(* root = |x + 1/n| -> |x|.  |x| = 1: (x + 1/n)^n = x^n (1 + 1/(x n))^n, modulus -> E^Re[1/x] != 0, diverges; x = 0: (1/n)^n converges. *)
{"root-21", "RootTest", Hold[(x + 1/n)^n], n, {}, Abs[x] < 1, True, {{x -> 0}, {x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}}},
(* root -> 1/2: converges. *)
{"root-22", "RootTest", Hold[((n^2 + 1)/(2 n^2 + 3))^n], n, {}, True, True, {}},
(* root = Sin[1/n] -> 0: converges. *)
{"root-23", "RootTest", Hold[Sin[1/n]^n], n, {}, True, True, {}},
(* root = Cos[1/n]^(n^2) = Exp[n^2 Log[Cos[1/n]]] -> E^(-1/2) < 1: converges. *)
{"root-24", "RootTest", Hold[Cos[1/n]^(n^3)], n, {}, True, True, {}},
(* root = Cos[1/n]^n -> 1: unevaluated.  Truth: term -> E^(-1/2) != 0, diverges. *)
{"root-25", "RootTest", Hold[Cos[1/n]^(n^2)], n, {}, False, False, {}},
(* root -> 1/3: converges. *)
{"root-26", "RootTest", Hold[n^5/3^n], n, {}, True, True, {}},
(* root -> 3: diverges. *)
{"root-27", "RootTest", Hold[3^n/n^5], n, {}, False, True, {}},
(* root = Exp[-1/Sqrt[n]] -> 1: unevaluated.  Truth: Exp[-Sqrt[n]] <= n^(-2) eventually, converges. *)
{"root-28", "RootTest", Hold[E^(-Sqrt[n])], n, {}, True, False, {}},
(* root = E^(-n) |x| -> 0 for every x: converges for all x. *)
{"root-29", "RootTest", Hold[E^(-n^2) x^n], n, {}, True, True, {}},
(* root = |x|^n -> 0, 1 or oo: conclusive off |x| = 1; on it |term| = 1, diverges. *)
{"root-30", "RootTest", Hold[x^(n^2)], n, {}, Abs[x] < 1, True, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}, {x -> I/2}}},
(* root -> 1: unevaluated.  Truth: Leibniz, converges. *)
{"root-31", "RootTest", Hold[(-1)^n/Sqrt[n]], n, {}, True, False, {}},
(* root -> 1: unevaluated.  Truth: ~ 1/Sqrt[Pi n], diverges. *)
{"root-32", "RootTest", Hold[Binomial[2 n, n]/4^n], n, {}, False, False, {}},
(* root = (n!)^(1/n) |x|/n -> |x|/E.  |x| = E: |term| = n! E^n/n^n ~ Sqrt[2 Pi n] -> oo, diverges. *)
{"root-33", "RootTest", Hold[n! x^n/n^n], n, {}, Abs[x] < E, True, {{x -> 2}, {x -> E}, {x -> -E}, {x -> I E}, {x -> 3}}},
(* root = |x|/(n!)^(1/n) -> 0: converges for all x. *)
{"root-34", "RootTest", Hold[x^n/n!], n, {}, True, True, {}},
(* root = Log[n]/n -> 0: converges. *)
{"root-35", "RootTest", Hold[(Log[n]/n)^n], n, {}, True, True, {}},
(* root = |1/2 + (-1)^n/n| -> 1/2 (a genuine limit): converges. *)
{"root-36", "RootTest", Hold[(1/2 + (-1)^n/n)^n], n, {}, True, True, {}},
(* Real a: root -> |a|; a = +-1 gives |term| = 1/n^2, converges. *)
{"root-37", "RootTest", Hold[a^n/n^2], n, {Assumptions -> Element[a, Reals]}, -1 <= a <= 1, True, {{a -> 1}, {a -> -1}, {a -> 1/2}, {a -> 2}, {a -> -3/2}}},
(* Real x: root = |x/(1+x)|, < 1 iff x^2 < (1+x)^2 iff x > -1/2; x = -1/2 gives (-1)^n, diverges; x = -1 makes every term undefined. *)
{"root-38", "RootTest", Hold[(x/(1 + x))^n], n, {Assumptions -> Element[x, Reals]}, x > -1/2, True, {{x -> 0}, {x -> -1/2}, {x -> -1/4}, {x -> -1}, {x -> 1}, {x -> -2}}},
(* root = |(n+a)/(2n)| -> 1/2 for every complex a: converges for all a. *)
{"root-39", "RootTest", Hold[((n + a)/(2 n))^n], n, {}, True, True, {}},
(* root -> |a|.  |a| = 1: term = a^n (1 + 1/(a n))^n (1 + 2/n)^(-n), modulus -> |E^(1/a - 2)| != 0, diverges; a = 0: (1/(n+2))^n converges. *)
{"root-40", "RootTest", Hold[((a n + 1)/(n + 2))^n], n, {}, Abs[a] < 1, True, {{a -> 0}, {a -> 1/2}, {a -> 1}, {a -> -1}, {a -> I}, {a -> 2}}},
(* root = 2/n -> 0: converges. *)
{"root-41", "RootTest", Hold[2^n/n^n], n, {}, True, True, {}},
(* root = n/2 -> oo: diverges. *)
{"root-42", "RootTest", Hold[n^n/2^n], n, {}, False, True, {}},
(* root -> 1/E: converges absolutely. *)
{"root-43", "RootTest", Hold[(-1)^n (1 - 1/n)^(n^2)], n, {}, True, True, {}},
(* Direction -> -1: with n = -m, |3^(-m)|^(1/m) = 1/3 < 1: converges. *)
{"root-44", "RootTest", Hold[3^n], n, {Direction -> -1}, True, True, {}},
(* root = n^(1000/n)/E -> 1/E: converges. *)
{"root-45", "RootTest", Hold[E^(-n) n^1000], n, {}, True, True, {}},
(* One-signed negative; root of |a_n| -> 1/E: converges. *)
{"root-46", "RootTest", Hold[-(1 - 1/n)^(n^2)], n, {}, True, True, {}},
(* root = |(1 + x/n)^n| -> |E^x| = E^Re[x].  Re[x] = 0, x = I y: n^2 Log[1 + I y/n] = I y n + y^2/2 + O(1/n), so |term| -> E^(y^2/2) >= 1, diverges. *)
{"root-47", "RootTest", Hold[(1 + x/n)^(n^2)], n, {}, Re[x] < 0, True, {{x -> -1}, {x -> 0}, {x -> I}, {x -> 1}, {x -> -1/2 + I}}},
(* Real x: as root-47, root -> E^x; x = 0: term 1, diverges. *)
{"root-48", "RootTest", Hold[(1 + x/n)^(n^2)], n, {Assumptions -> Element[x, Reals]}, x < 0, True, {{x -> -1}, {x -> 0}, {x -> 1}, {x -> -1/100}}},
(* Assumption x < 0: root -> -x; x = -1 gives (-1)^n/n^2, converges absolutely. *)
{"root-49", "RootTest", Hold[x^n/n^2], n, {Assumptions -> x < 0}, x >= -1, True, {{x -> -1}, {x -> -1/2}, {x -> -2}, {x -> -101/100}}},
(* Binomial[3n,n] ~ (27/4)^n Sqrt[3/(4 Pi n)]: root -> 27|x|/4.  |x| = 4/27: amplitude decreasing (ratio (36n^2+36n+8)/(36n^2+54n+18) < 1) ~ n^(-1/2): diverges at x = 4/27, Dirichlet elsewhere on the circle. *)
{"root-50", "RootTest", Hold[Binomial[3 n, n] x^n], n, {}, Abs[x] <= 4/27 && x != 4/27, True, {{x -> 1/10}, {x -> 4/27}, {x -> -4/27}, {x -> 4 I/27}, {x -> 1/5}}},
(* root = 1/n -> 0: converges. *)
{"root-51", "RootTest", Hold[1/n^n], n, {}, True, True, {}},
(* ======================================================================== *)
(*                                RaabeTest                                 *)
(* ======================================================================== *)
(* q = (1 + 1/n)^2, R = lim n (q - 1) = 2 > 1: converges. *)
{"raabe-01", "RaabeTest", Hold[1/n^2], n, {}, True, True, {}},
(* R = 1 exactly, no parameter: conclusive nowhere -> unevaluated.  Truth: harmonic diverges. *)
{"raabe-02", "RaabeTest", Hold[1/n], n, {}, False, False, {}},
(* q = (1 + 1/n)(1 + Log[1 + 1/n]/Log[n]): n (q - 1) = 1 + 1/Log[n] + o -> 1: unevaluated.  Truth: Int dx/(x Log[x]) = Log[Log[x]] -> oo, diverges. *)
{"raabe-03", "RaabeTest", Hold[1/(n Log[n])], {n, 2, Infinity}, {}, False, False, {}},
(* n (q - 1) = 1 + 2/Log[n] + o -> 1: unevaluated.  Truth: Int dx/(x Log[x]^2) finite, converges. *)
{"raabe-04", "RaabeTest", Hold[1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, False, {}},
(* Real p: positive terms, R = p; conclusive for p != 1, p = 1 completed (harmonic, diverges). *)
{"raabe-05", "RaabeTest", Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}, {p -> -1}}},
(* Complex p: n^-p is not real, so the terms are not one-signed -> unevaluated.  Truth: Re[p] > 1 (|term| = n^-Re[p]; at Re[p] = 1, Im[p] != 0 the partial sums oscillate, Euler-Maclaurin). *)
{"raabe-06", "RaabeTest", Hold[1/n^p], n, {}, Re[p] > 1, False, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 2 + I}, {p -> 1 + I}}},
(* q = 2(n+1)/(2n+1) = 1 + 1/(2n+1): R = 1/2 < 1, diverges. *)
{"raabe-07", "RaabeTest", Hold[Binomial[2 n, n]/4^n], n, {}, False, True, {}},
(* q = (1 + 1/(2n+1))(1 + 1/n): R = 3/2 > 1, converges. *)
{"raabe-08", "RaabeTest", Hold[Binomial[2 n, n]/(4^n n)], n, {}, True, True, {}},
(* R = 1/2 + 1/2 = 1, no parameter: unevaluated.  Truth: ~ 1/(Sqrt[Pi] n), diverges. *)
{"raabe-09", "RaabeTest", Hold[Binomial[2 n, n]/(4^n Sqrt[n])], n, {}, False, False, {}},
(* Real p: R = 1/2 + p, conclusive for p != 1/2; p = 1/2 (raabe-09) diverges: term ~ n^(-1/2 - p)/Sqrt[Pi]. *)
{"raabe-10", "RaabeTest", Hold[Binomial[2 n, n]/(4^n n^p)], n, {Assumptions -> Element[p, Reals]}, p > 1/2, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> 3/4}, {p -> -1}}},
(* a, b > 0: q = (n+b)/(n+a), R = b - a; at b - a = 1 the term = (Gamma[b]/Gamma[a]) Gamma[n+a]/Gamma[n+b] ~ C/n diverges. *)
{"raabe-11", "RaabeTest", Hold[Pochhammer[a, n]/Pochhammer[b, n]], n, {Assumptions -> a > 0 && b > 0}, b - a > 1, True, {{a -> 1, b -> 3}, {a -> 1, b -> 2}, {a -> 1/2, b -> 1}, {a -> 2, b -> 7/2}, {a -> 3, b -> 1}}},
(* c > 0: q = (n+c)/(n+1), R = c - 1; c = 2 gives n!/(n+1)! = 1/(n+1), diverges. *)
{"raabe-12", "RaabeTest", Hold[n!/Pochhammer[c, n]], n, {Assumptions -> c > 0}, c > 2, True, {{c -> 3}, {c -> 2}, {c -> 1}, {c -> 5/2}, {c -> 1/2}}},
(* q = ((2n+1)/(2n+2))(1 + 1/n)^2 = 1 + 3/(2n) + O(n^-2): R = 3/2, converges (term ~ Sqrt[Pi] n^(-3/2)). *)
{"raabe-13", "RaabeTest", Hold[4^n n!^2/((2 n)! n^2)], n, {}, True, True, {}},
(* q = E/(1 + 1/n)^n = 1 + 1/(2n) + O(n^-2): R = 1/2, diverges. *)
{"raabe-14", "RaabeTest", Hold[n^n/(n! E^n)], n, {}, False, True, {}},
(* Real p: R = 1/2 + p; p = 1/2 gives ~ 1/(Sqrt[2 Pi] n), diverges. *)
{"raabe-15", "RaabeTest", Hold[n^n/(n! E^n n^p)], n, {Assumptions -> Element[p, Reals]}, p > 1/2, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> 3/4}, {p -> -1}}},
(* q = (1 + 1/n)^(n+2)/E = 1 + 3/(2n) + O(n^-2): R = 3/2, converges (term ~ Sqrt[2 Pi] n^(-3/2)). *)
{"raabe-16", "RaabeTest", Hold[n! E^n/n^(n + 2)], n, {}, True, True, {}},
(* Complex x: x^n is not one-signed -> unevaluated.  Truth: geometric, |x| < 1. *)
{"raabe-17", "RaabeTest", Hold[x^n], n, {}, Abs[x] < 1, False, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> 2}}},
(* Alternating: not one-signed -> unevaluated.  Truth: absolutely convergent. *)
{"raabe-18", "RaabeTest", Hold[(-1)^n/n^2], n, {}, True, False, {}},
(* Sin[n] changes sign infinitely often: not one-signed -> unevaluated.  Truth: |term| <= 1/n^2, converges. *)
{"raabe-19", "RaabeTest", Hold[Sin[n]/n^2], n, {}, True, False, {}},
(* One-signed negative: apply to -f, R = 2: converges. *)
{"raabe-20", "RaabeTest", Hold[-1/n^2], n, {}, True, True, {}},
(* One-signed negative: R = 1/2 < 1, diverges. *)
{"raabe-21", "RaabeTest", Hold[-1/Sqrt[n]], n, {}, False, True, {}},
(* Positive, but q alternates near 3 and 1/3: n (q - 1) has no limit -> unevaluated.  Truth: term <= 3/n^2, converges. *)
{"raabe-22", "RaabeTest", Hold[(2 + (-1)^n)/n^2], n, {}, True, False, {}},
(* R = 2: converges. *)
{"raabe-23", "RaabeTest", Hold[1/(n^2 + 1)], n, {}, True, True, {}},
(* Eventually positive (n >= 4); R = 3: converges. *)
{"raabe-24", "RaabeTest", Hold[1/(n^3 - 10 n)], n, {}, True, True, {}},
(* q = 1 + 1/n + O(n^-2): R = 1, unevaluated.  Truth: ~ 1/n, diverges. *)
{"raabe-25", "RaabeTest", Hold[n/(n^2 + 1)], n, {}, False, False, {}},
(* R = 2 - 1/2 = 3/2: converges. *)
{"raabe-26", "RaabeTest", Hold[Sqrt[n]/(n^2 + 1)], n, {}, True, True, {}},
(* n (q - 1) = 3/2 + 1/Log[n] + o -> 3/2: converges. *)
{"raabe-27", "RaabeTest", Hold[1/(n^(3/2) Log[n])], {n, 2, Infinity}, {}, True, True, {}},
(* n (q - 1) = 2 - 1/Log[n] + o -> 2: converges. *)
{"raabe-28", "RaabeTest", Hold[Log[n]/n^2], {n, 2, Infinity}, {}, True, True, {}},
(* n (q - 1) = 1 - 5/Log[n] + o -> 1: unevaluated.  Truth: >= 1/n eventually, diverges. *)
{"raabe-29", "RaabeTest", Hold[Log[n]^5/n], {n, 2, Infinity}, {}, False, False, {}},
(* Real p: R = p; p = 1 completed by the engine: 1/(n Log[n]) diverges. *)
{"raabe-30", "RaabeTest", Hold[1/(n^p Log[n])], {n, 2, Infinity}, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}}},
(* Real p: R = p; p = 1 completed: 1/(n Log[n]^2) converges, so the boundary is included. *)
{"raabe-31", "RaabeTest", Hold[1/(n^p Log[n]^2)], {n, 2, Infinity}, {Assumptions -> Element[p, Reals]}, p >= 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}, {p -> 0}}},
(* q = (n+2)/(n+1/2): R = 3/2, converges (term ~ n^(-3/2)). *)
{"raabe-32", "RaabeTest", Hold[Gamma[n + 1/2]/Gamma[n + 2]], n, {}, True, True, {}},
(* Real a, b: Gamma[n+a], Gamma[n+b] eventually positive; q = (n+b)/(n+a), R = b - a; b - a = 1 gives ~ 1/n, diverges. *)
{"raabe-33", "RaabeTest", Hold[Gamma[n + a]/Gamma[n + b]], n, {Assumptions -> Element[a, Reals] && Element[b, Reals]}, b - a > 1, True, {{a -> 0, b -> 2}, {a -> 0, b -> 1}, {a -> 1/2, b -> 1}, {a -> -1/2, b -> 1}, {a -> 3, b -> 1}, {a -> -3/2, b -> -1/2}}},
(* k > 0: q = Binomial[n+1+k,k]/Binomial[n+k,k] = (n+1+k)/(n+1), R = k; k = 1 gives 1/(n+1), diverges. *)
{"raabe-34", "RaabeTest", Hold[1/Binomial[n + k, k]], n, {Assumptions -> k > 0}, k > 1, True, {{k -> 2}, {k -> 1}, {k -> 1/2}, {k -> 3}}},
(* Positive, ~ 1/n^2: R = 2, converges. *)
{"raabe-35", "RaabeTest", Hold[ArcTan[1/n^2]], n, {}, True, True, {}},
(* Positive, Sin[1/n] = 1/n - 1/(6 n^3) + ...: R = 1, unevaluated.  Truth: limit comparison with 1/n, diverges. *)
{"raabe-36", "RaabeTest", Hold[Sin[1/n]], n, {}, False, False, {}},
(* Positive, 1 - Cos[1/n] ~ 1/(2 n^2): R = 2, converges. *)
{"raabe-37", "RaabeTest", Hold[1 - Cos[1/n]], n, {}, True, True, {}},
(* Positive, ~ 1/n + 1/(2 n^2): R = 1, unevaluated.  Truth: diverges. *)
{"raabe-38", "RaabeTest", Hold[E^(1/n) - 1], n, {}, False, False, {}},
(* q = Exp[Sqrt[n+1] - Sqrt[n]] = 1 + 1/(2 Sqrt[n]) + ...: n (q - 1) -> oo > 1, converges. *)
{"raabe-39", "RaabeTest", Hold[E^(-Sqrt[n])], n, {}, True, True, {}},
(* q = (1/2)(1 + 1/n)^2 -> 1/2: n (q - 1) -> -oo < 1, diverges. *)
{"raabe-40", "RaabeTest", Hold[2^n/n^2], n, {}, False, True, {}},
(* q = 2: n (q - 1) -> oo, converges. *)
{"raabe-41", "RaabeTest", Hold[1/2^n], n, {}, True, True, {}},
(* q = (n+2)/(n+1/2): R = 3/2, converges (term ~ n^(-3/2)). *)
{"raabe-42", "RaabeTest", Hold[Pochhammer[1/2, n]/Pochhammer[2, n]], n, {}, True, True, {}},
(* q = (n+4/3)/(n+1/3): R = 1, unevaluated.  Truth: the term is (1/3)/(n + 1/3), diverges. *)
{"raabe-43", "RaabeTest", Hold[Pochhammer[1/3, n]/Pochhammer[4/3, n]], n, {}, False, False, {}},
(* a > 0: q = (n+1)/(n+a), R = 1 - a < 1 for every a: conclusive (divergent) everywhere.  Truth: ~ n^(a-1)/Gamma[a], diverges. *)
{"raabe-44", "RaabeTest", Hold[Pochhammer[a, n]/n!], n, {Assumptions -> a > 0}, False, True, {}},
(* -1 < a < 0: every term (n >= 1) negative, one-signed; R = 1 - a in (1, 2): converges. *)
{"raabe-45", "RaabeTest", Hold[Pochhammer[a, n]/n!], n, {Assumptions -> -1 < a < 0}, True, True, {}},
(* Assumption p > 2 decides: R = p > 1 everywhere, converges. *)
{"raabe-46", "RaabeTest", Hold[1/n^p], n, {Assumptions -> p > 2}, True, True, {}},
(* Real p: p > 0: n (q - 1) ~ p n^p -> oo (p < 1) or q -> E^... (p >= 1): converges.  p = 0: q = 1, R = 0.  p < 0: n (q - 1) ~ p n^p -> 0: diverges (term -> 1).  Conclusive everywhere. *)
{"raabe-47", "RaabeTest", Hold[Exp[-n^p]], n, {Assumptions -> Element[p, Reals]}, p > 0, True, {{p -> 1}, {p -> 0}, {p -> -1}, {p -> 1/2}, {p -> 2}}},
(* Positive: term = 1/(n (n + (-1)^n)); n (q - 1) -> 0 on even n and 4 on odd n: no limit -> unevaluated.  Truth: term <= 1/(n (n-1)), converges. *)
{"raabe-48", "RaabeTest", Hold[1/(n^2 + (-1)^n n)], {n, 2, Infinity}, {}, True, False, {}},
(* a, b, c > 0 (2F1 at 1): q = (n+c)(n+1)/((n+a)(n+b)) = 1 + (c + 1 - a - b)/n + O(n^-2), R = c + 1 - a - b; at R = 1 the term ~ Gamma[c]/(Gamma[a] Gamma[b]) n^(-1), diverges.  Gauss's theorem: c > a + b. *)
{"raabe-49", "RaabeTest", Hold[Pochhammer[a, n] Pochhammer[b, n]/(Pochhammer[c, n] n!)], n, {Assumptions -> a > 0 && b > 0 && c > 0}, c > a + b, True, {{a -> 1, b -> 1, c -> 3}, {a -> 1, b -> 1, c -> 2}, {a -> 1/2, b -> 1/2, c -> 1}, {a -> 1, b -> 2, c -> 2}, {a -> 1/2, b -> 1/3, c -> 1}}},
(* x > 0: q = 1/x, n (q - 1) -> oo (x < 1), -oo (x > 1), 0 (x = 1): conclusive everywhere. *)
{"raabe-50", "RaabeTest", Hold[x^n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 99/100}}},
(* x > 0: n (q - 1) -> +-oo off x = 1; x = 1: R = 1, completed (harmonic, diverges). *)
{"raabe-51", "RaabeTest", Hold[x^n/n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 99/100}}},
(* x > 0: x = 1 gives R = 2, converges; off it +-oo. *)
{"raabe-52", "RaabeTest", Hold[x^n/n^2], n, {Assumptions -> x > 0}, x <= 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 101/100}}},
(* Assumption 0 < p < 1: R = p < 1 everywhere, diverges. *)
{"raabe-53", "RaabeTest", Hold[1/n^p], n, {Assumptions -> 0 < p < 1}, False, True, {}},
(* ======================================================================== *)
(*                               IntegralTest                               *)
(* ======================================================================== *)
(* Positive decreasing; Int dx/x^2 finite: converges. *)
{"integral-01", "IntegralTest", Hold[1/n^2], n, {}, True, True, {}},
(* Int dx/x = Log[x] -> oo: diverges. *)
{"integral-02", "IntegralTest", Hold[1/n], n, {}, False, True, {}},
(* Int dx/(x Log[x]) = Log[Log[x]] -> oo: diverges. *)
{"integral-03", "IntegralTest", Hold[1/(n Log[n])], {n, 2, Infinity}, {}, False, True, {}},
(* Int dx/(x Log[x]^2) = -1/Log[x], finite: converges. *)
{"integral-04", "IntegralTest", Hold[1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, True, {}},
(* Int = Log[Log[Log[x]]] -> oo: diverges. *)
{"integral-05", "IntegralTest", Hold[1/(n Log[n] Log[Log[n]])], {n, 3, Infinity}, {}, False, True, {}},
(* Int = -1/Log[Log[x]], finite: converges. *)
{"integral-06", "IntegralTest", Hold[1/(n Log[n] Log[Log[n]]^2)], {n, 3, Infinity}, {}, True, True, {}},
(* Real p: positive, eventually monotone; u = Log[x]: Int du/u^p converges iff p > 1. *)
{"integral-07", "IntegralTest", Hold[1/(n Log[n]^p)], {n, 2, Infinity}, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}, {p -> -1}}},
(* Real p: positive, monotone (constant at p = 0); Int dx/x^p converges iff p > 1. *)
{"integral-08", "IntegralTest", Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}, {p -> 0}}},
(* Real p, q: Log[x]^q x^-p eventually monotone; p > 1 converges, p < 1 diverges; p = 1: Int u^q du converges iff q < -1. *)
{"integral-09", "IntegralTest", Hold[Log[n]^q/n^p], {n, 2, Infinity}, {Assumptions -> Element[p, Reals] && Element[q, Reals]}, p > 1 || (p == 1 && q < -1), True, {{p -> 2, q -> 5}, {p -> 1, q -> -2}, {p -> 1, q -> -1}, {p -> 1, q -> 0}, {p -> 1/2, q -> -10}, {p -> 3/2, q -> 0}}},
(* Int E^(-Sqrt[x]) dx = finite (u = Sqrt[x], Int 2 u E^(-u) du): converges. *)
{"integral-10", "IntegralTest", Hold[E^(-Sqrt[n])], n, {}, True, True, {}},
(* Decreasing for x >= 1/Sqrt[2]; Int x E^(-x^2) dx = 1/2 E^(-x^2): converges. *)
{"integral-11", "IntegralTest", Hold[n E^(-n^2)], n, {}, True, True, {}},
(* Int dx/(x^2 + 1) = ArcTan: converges. *)
{"integral-12", "IntegralTest", Hold[1/(n^2 + 1)], n, {}, True, True, {}},
(* Not one-signed -> unevaluated.  Truth: absolutely convergent. *)
{"integral-13", "IntegralTest", Hold[Sin[n]/n^2], n, {}, True, False, {}},
(* Positive but not monotone (the derivative changes sign infinitely often) -> unevaluated.  Truth: <= 3/n^2, converges. *)
{"integral-14", "IntegralTest", Hold[(2 + Sin[n])/n^2], n, {}, True, False, {}},
(* Positive, not monotone -> unevaluated.  Truth: >= 1/n, diverges. *)
{"integral-15", "IntegralTest", Hold[(2 + Cos[n])/n], n, {}, False, False, {}},
(* Prime[n] is not a smooth function of n -> unevaluated (spec example).  Truth: Euler, the sum of prime reciprocals diverges. *)
{"integral-16", "IntegralTest", Hold[1/Prime[n]], n, {}, False, False, {}},
(* Int dx/(x^2 Log[x]) <= Int dx/x^2 tail: converges. *)
{"integral-17", "IntegralTest", Hold[1/(n^2 Log[n])], {n, 2, Infinity}, {}, True, True, {}},
(* Int dx/(x Sqrt[Log[x]]) = 2 Sqrt[Log[x]] -> oo: diverges. *)
{"integral-18", "IntegralTest", Hold[1/(n Sqrt[Log[n]])], {n, 2, Infinity}, {}, False, True, {}},
(* One-signed negative, apply to -f: converges. *)
{"integral-19", "IntegralTest", Hold[-1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, True, {}},
(* One-signed negative: diverges. *)
{"integral-20", "IntegralTest", Hold[-1/(n Log[n])], {n, 2, Infinity}, {}, False, True, {}},
(* Decreasing for x > Sqrt[E]; Int Log[x]/x^2 dx = -(1 + Log[x])/x: converges. *)
{"integral-21", "IntegralTest", Hold[Log[n]/n^2], {n, 2, Infinity}, {}, True, True, {}},
(* Decreasing for x > E; Int Log[x]/x dx = Log[x]^2/2 -> oo: diverges. *)
{"integral-22", "IntegralTest", Hold[Log[n]/n], {n, 2, Infinity}, {}, False, True, {}},
(* f = x^(-1 - 1/x): (Log f)' = (Log[x] - x - 1)/x^2 < 0, decreasing; f ~ 1/x (x^(-1/x) -> 1): Int diverges. *)
{"integral-23", "IntegralTest", Hold[1/n^(1 + 1/n)], n, {}, False, True, {}},
(* Eventually decreasing; u = Log[x]: Int E^(-u/Log[u]) du, and u/Log[u] >= 2 Log[u] eventually, so the integrand <= u^-2: converges. *)
{"integral-24", "IntegralTest", Hold[1/n^(1 + 1/Log[Log[n]])], {n, 3, Infinity}, {}, True, True, {}},
(* u = Log[x]: Int E^(-u/Sqrt[u]) du = Int E^(-Sqrt[u]) du, finite: converges. *)
{"integral-25", "IntegralTest", Hold[1/n^(1 + 1/Sqrt[Log[n]])], {n, 2, Infinity}, {}, True, True, {}},
(* Log[n]^(1/Log[Log[n]]) = E exactly, so the term is 1/(E n Log[n]): diverges. *)
{"integral-26", "IntegralTest", Hold[1/(n Log[n]^(1 + 1/Log[Log[n]]))], {n, 3, Infinity}, {}, False, True, {}},
(* Real p, q: p > 1 converges, p < 1 diverges; p = 1: Int du/u^q converges iff q > 1. *)
{"integral-27", "IntegralTest", Hold[1/(n^p Log[n]^q)], {n, 2, Infinity}, {Assumptions -> Element[p, Reals] && Element[q, Reals]}, p > 1 || (p == 1 && q > 1), True, {{p -> 2, q -> -5}, {p -> 1, q -> 2}, {p -> 1, q -> 1}, {p -> 1, q -> 0}, {p -> 1/2, q -> 10}, {p -> 3/2, q -> 0}}},
(* Complex p: n^-p not real, not one-signed -> unevaluated.  Truth: Re[p] > 1. *)
{"integral-28", "IntegralTest", Hold[1/n^p], n, {}, Re[p] > 1, False, {{p -> 2}, {p -> 1}, {p -> 1 + I}, {p -> 3/2 + I}}},
(* x > 0: x^t positive, monotone; Int x^t dt converges iff x < 1. *)
{"integral-29", "IntegralTest", Hold[x^n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 99/100}}},
(* Real a: positive, eventually monotone; Int t^2 E^(-a t) dt converges iff a > 0. *)
{"integral-30", "IntegralTest", Hold[n^2 E^(-a n)], n, {Assumptions -> Element[a, Reals]}, a > 0, True, {{a -> 1}, {a -> 0}, {a -> -1}, {a -> 1/10}}},
(* n^2 - 3n + 3 > 0 (discriminant -3), increasing for n >= 2: ~ 1/n^2, converges. *)
{"integral-31", "IntegralTest", Hold[1/(n^2 - 3 n + 3)], n, {}, True, True, {}},
(* Positive, eventually decreasing, ~ 1/n^2: converges. *)
{"integral-32", "IntegralTest", Hold[1/(n - Log[n])^2], n, {}, True, True, {}},
(* ~ 1/n: diverges. *)
{"integral-33", "IntegralTest", Hold[1/(n + Log[n])], n, {}, False, True, {}},
(* ~ x^(-3/2): converges. *)
{"integral-34", "IntegralTest", Hold[1/Sqrt[n^3 + 1]], n, {}, True, True, {}},
(* Positive from n = 5 (5^(3/2) > 11), decreasing, ~ x^(-3/2): converges. *)
{"integral-35", "IntegralTest", Hold[1/(n^(3/2) - 10)], {n, 5, Infinity}, {}, True, True, {}},
(* Positive, decreasing, <= Pi/(2 x^2): converges. *)
{"integral-36", "IntegralTest", Hold[ArcTan[n]/n^2], n, {}, True, True, {}},
(* Pi/2 - ArcTan[x] = ArcTan[1/x] ~ 1/x, decreasing: diverges. *)
{"integral-37", "IntegralTest", Hold[Pi/2 - ArcTan[n]], n, {}, False, True, {}},
(* ~ 1/x^2: converges. *)
{"integral-38", "IntegralTest", Hold[(Pi/2 - ArcTan[n])^2], n, {}, True, True, {}},
(* ArcCot[x] ~ 1/x, positive decreasing: diverges. *)
{"integral-39", "IntegralTest", Hold[ArcCot[n]], n, {}, False, True, {}},
(* HarmonicNumber[x] ~ Log[x] + EulerGamma, increasing: the term ~ 1/(x Log[x]^2), decreasing; converges. *)
{"integral-40", "IntegralTest", Hold[1/(n HarmonicNumber[n]^2)], n, {}, True, True, {}},
(* 1/Gamma[x+1] positive, eventually decreasing, super-exponentially small: converges. *)
{"integral-41", "IntegralTest", Hold[1/n!], n, {}, True, True, {}},
(* Eventually decreasing; Int x^2 2^(-x) dx finite: converges. *)
{"integral-42", "IntegralTest", Hold[n^2/2^n], n, {}, True, True, {}},
(* Positive, eventually increasing (monotone), term -> oo: Int diverges. *)
{"integral-43", "IntegralTest", Hold[2^n/n^2], n, {}, False, True, {}},
(* x^(-Log[x]) = E^(-Log[x]^2), decreasing; <= x^-2 once Log[x] >= 2: converges. *)
{"integral-44", "IntegralTest", Hold[n^(-Log[n])], n, {}, True, True, {}},
(* Log[x]^(-Log[x]) = x^(-Log[Log[x]]), eventually decreasing; <= x^-2 once Log[Log[x]] >= 2: converges. *)
{"integral-45", "IntegralTest", Hold[Log[n]^(-Log[n])], {n, 2, Infinity}, {}, True, True, {}},
(* 1/Log[x]^2 >= 1/x eventually: diverges. *)
{"integral-46", "IntegralTest", Hold[1/Log[n]^2], {n, 2, Infinity}, {}, False, True, {}},
(* Log[x]^Log[Log[x]] = E^(Log[Log[x]]^2), and Log[Log[x]]^2 < Log[x] eventually, so the term > 1/x: diverges. *)
{"integral-47", "IntegralTest", Hold[1/Log[n]^Log[Log[n]]], {n, 3, Infinity}, {}, False, True, {}},
(* Real p: v = Log[Log[x]]: Int dv/v^p converges iff p > 1. *)
{"integral-48", "IntegralTest", Hold[1/(n Log[n] Log[Log[n]]^p)], {n, 3, Infinity}, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}}},
(* Real p: eventually decreasing; Int x^p E^(-x) dx finite for every p: converges for all p. *)
{"integral-49", "IntegralTest", Hold[E^(-n) n^p], n, {Assumptions -> Element[p, Reals]}, True, True, {}},
(* Real p, one-signed negative: apply to -f; p > 1. *)
{"integral-50", "IntegralTest", Hold[-1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}}},
(* Assumption p > 1 decides: converges. *)
{"integral-51", "IntegralTest", Hold[1/(n Log[n]^p)], {n, 2, Infinity}, {Assumptions -> p > 1}, True, True, {}},
(* Positive but not monotone (a_(2k+2) > a_(2k+1)) and not smooth ((-1)^n) -> unevaluated.  Truth: <= 3/(2 n^2), converges. *)
{"integral-52", "IntegralTest", Hold[(1 + (-1)^n/2)/n^2], n, {}, True, False, {}},
(* Sqrt[x+1] - Sqrt[x] = 1/(Sqrt[x+1] + Sqrt[x]), decreasing ~ 1/(2 Sqrt[x]): diverges. *)
{"integral-53", "IntegralTest", Hold[Sqrt[n + 1] - Sqrt[n]], n, {}, False, True, {}},
(* Second difference of Sqrt: ~ -1/(4 x^(3/2)), one-signed negative, increasing to 0: converges. *)
{"integral-54", "IntegralTest", Hold[Sqrt[n + 1] - 2 Sqrt[n] + Sqrt[n - 1]], n, {}, True, True, {}},
(* Log[1 + 1/x^2] ~ 1/x^2, decreasing: converges. *)
{"integral-55", "IntegralTest", Hold[Log[1 + 1/n^2]], n, {}, True, True, {}},
(* Log[1 + 1/x] ~ 1/x, decreasing (telescopes to Log[n+1]): diverges. *)
{"integral-56", "IntegralTest", Hold[Log[1 + 1/n]], n, {}, False, True, {}},
(* x > 0: x^t/t positive, eventually monotone; Int converges iff x < 1 (x = 1: Log diverges). *)
{"integral-57", "IntegralTest", Hold[x^n/n], n, {Assumptions -> x > 0}, x < 1, True, {{x -> 1/2}, {x -> 1}, {x -> 2}, {x -> 99/100}}},
(* ======================================================================== *)
(*                                GaussTest                                 *)
(* ======================================================================== *)
(* q = 1 + 1/n exactly: h = 1, Gauss decides (divergent), unlike Raabe. *)
{"gauss-01", "GaussTest", Hold[1/n], n, {}, False, True, {}},
(* q = 1 + 2/n + 1/n^2: h = 2, converges. *)
{"gauss-02", "GaussTest", Hold[1/n^2], n, {}, True, True, {}},
(* Real p: q = (1 + 1/n)^p = 1 + p/n + O(n^-2): h = p; conclusive at every p (p = 1 divergent). *)
{"gauss-03", "GaussTest", Hold[1/n^p], n, {Assumptions -> Element[p, Reals]}, p > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}, {p -> 0}}},
(* q = 1 + 1/n + 2/(n Log[n]) + ...: the remainder is not O(n^(-1-d)) -> inapplicable.  Truth: Int dx/(x Log[x]^2) finite, converges. *)
{"gauss-04", "GaussTest", Hold[1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, False, {}},
(* q = 1 + 1/n + 1/(n Log[n]) + ...: inapplicable.  Truth: diverges. *)
{"gauss-05", "GaussTest", Hold[1/(n Log[n])], {n, 2, Infinity}, {}, False, False, {}},
(* q = 1 + 2/n - 1/(n Log[n]) + ...: inapplicable.  Truth: converges. *)
{"gauss-06", "GaussTest", Hold[Log[n]/n^2], {n, 2, Infinity}, {}, True, False, {}},
(* q = 1 + 1/(2n+1) = 1 + 1/(2n) + O(n^-2): h = 1/2, diverges. *)
{"gauss-07", "GaussTest", Hold[Binomial[2 n, n]/4^n], n, {}, False, True, {}},
(* q = 1 + 1/n + O(n^-2): h = 1 (Raabe is inconclusive here), Gauss decides: diverges (~ 1/(Sqrt[Pi] n)). *)
{"gauss-08", "GaussTest", Hold[Binomial[2 n, n]/(4^n Sqrt[n])], n, {}, False, True, {}},
(* h = 3/2: converges. *)
{"gauss-09", "GaussTest", Hold[Binomial[2 n, n]/(4^n n)], n, {}, True, True, {}},
(* Real p: h = 1/2 + p; p = 1/2 is h = 1, divergent. *)
{"gauss-10", "GaussTest", Hold[Binomial[2 n, n]/(4^n n^p)], n, {Assumptions -> Element[p, Reals]}, p > 1/2, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> 3/4}, {p -> -1}}},
(* a, b > 0: q = (n+b)/(n+a) = 1 + (b-a)/n + O(n^-2), h = b - a; converges iff b - a > 1. *)
{"gauss-11", "GaussTest", Hold[Pochhammer[a, n]/Pochhammer[b, n]], n, {Assumptions -> a > 0 && b > 0}, b - a > 1, True, {{a -> 1, b -> 3}, {a -> 1, b -> 2}, {a -> 1/2, b -> 1}, {a -> 2, b -> 7/2}, {a -> 3, b -> 1}}},
(* 2F1 at 1, a, b, c > 0: h = c + 1 - a - b; Gauss: converges iff c > a + b. *)
{"gauss-12", "GaussTest", Hold[Pochhammer[a, n] Pochhammer[b, n]/(Pochhammer[c, n] n!)], n, {Assumptions -> a > 0 && b > 0 && c > 0}, c > a + b, True, {{a -> 1, b -> 1, c -> 3}, {a -> 1, b -> 1, c -> 2}, {a -> 1/2, b -> 1/2, c -> 1}, {a -> 1, b -> 2, c -> 2}, {a -> 1/2, b -> 1/3, c -> 1}}},
(* Wallis product = Binomial[2n,n]/4^n: q = (2n+2)/(2n+1), h = 1/2, diverges. *)
{"gauss-13", "GaussTest", Hold[Product[(2 k - 1)/(2 k), {k, 1, n}]], n, {}, False, True, {}},
(* Squared: q = (1 + 1/(2n+1))^2 = 1 + 1/n + O(n^-2), h = 1: diverges (~ 1/(Pi n)). *)
{"gauss-14", "GaussTest", Hold[Product[(2 k - 1)/(2 k), {k, 1, n}]^2], n, {}, False, True, {}},
(* Cubed: h = 3/2, converges (~ (Pi n)^(-3/2)). *)
{"gauss-15", "GaussTest", Hold[Product[(2 k - 1)/(2 k), {k, 1, n}]^3], n, {}, True, True, {}},
(* Real p: q = 1 + p/(2n) + O(n^-2), h = p/2; converges iff p > 2 (p = 2 divergent). *)
{"gauss-16", "GaussTest", Hold[Product[(2 k - 1)/(2 k), {k, 1, n}]^p], n, {Assumptions -> Element[p, Reals]}, p > 2, True, {{p -> 3}, {p -> 2}, {p -> 1}, {p -> 0}, {p -> 4}, {p -> 5/2}}},
(* a, b > 0: the product is Pochhammer[a+1,n]/Pochhammer[b+1,n]; q = (n+1+b)/(n+1+a), h = b - a. *)
{"gauss-17", "GaussTest", Hold[Product[(k + a)/(k + b), {k, 1, n}]], n, {Assumptions -> a > 0 && b > 0}, b - a > 1, True, {{a -> 1, b -> 3}, {a -> 1, b -> 2}, {a -> 1/2, b -> 1}, {a -> 1/2, b -> 2}, {a -> 2, b -> 1}}},
(* The product telescopes to n + 1: q = (n+1)/(n+2), h = -1, diverges. *)
{"gauss-18", "GaussTest", Hold[Product[1 + 1/k, {k, 1, n}]], n, {}, False, True, {}},
(* Factors positive; q = (3n+3)/(3n+1) = 1 + 2/(3n) + O(n^-2), h = 2/3: diverges. *)
{"gauss-19", "GaussTest", Hold[Product[1 - 2/(3 k), {k, 1, n}]], n, {}, False, True, {}},
(* Factors positive from k = 2; q = (2n+2)/(2n-1) = 1 + 3/(2n) + O(n^-2), h = 3/2: converges. *)
{"gauss-20", "GaussTest", Hold[Product[1 - 3/(2 k), {k, 2, n}]], n, {}, True, True, {}},
(* q = (n+1)/(n+1/2), h = 1/2: diverges. *)
{"gauss-21", "GaussTest", Hold[Pochhammer[1/2, n]/n!], n, {}, False, True, {}},
(* h = 1 (the Legendre K series at modulus 1): diverges. *)
{"gauss-22", "GaussTest", Hold[Pochhammer[1/2, n]^2/n!^2], n, {}, False, True, {}},
(* h = 3/2: converges. *)
{"gauss-23", "GaussTest", Hold[Pochhammer[1/2, n]^3/n!^3], n, {}, True, True, {}},
(* a > 0: q = ((n+1)/(n+a))^2 = 1 + 2(1-a)/n + O(n^-2), h = 2 - 2a > 1 iff a < 1/2 (a = 1/2 divergent). *)
{"gauss-24", "GaussTest", Hold[Pochhammer[a, n]^2/n!^2], n, {Assumptions -> a > 0}, a < 1/2, True, {{a -> 1/4}, {a -> 1/2}, {a -> 1}, {a -> 1/3}, {a -> 2}}},
(* c > 0: q = (n+c)/(n+1), h = c - 1; c = 2 divergent. *)
{"gauss-25", "GaussTest", Hold[n!/Pochhammer[c, n]], n, {Assumptions -> c > 0}, c > 2, True, {{c -> 3}, {c -> 2}, {c -> 1}, {c -> 5/2}, {c -> 1/2}}},
(* q = (n+1)/(n+1/2): h = 1/2, diverges. *)
{"gauss-26", "GaussTest", Hold[Gamma[n + 1/2]/Gamma[n + 1]], n, {}, False, True, {}},
(* Real a, b: h = b - a. *)
{"gauss-27", "GaussTest", Hold[Gamma[n + a]/Gamma[n + b]], n, {Assumptions -> Element[a, Reals] && Element[b, Reals]}, b - a > 1, True, {{a -> 0, b -> 2}, {a -> 0, b -> 1}, {a -> 1/2, b -> 1}, {a -> -1/2, b -> 1}, {a -> 3, b -> 1}, {a -> -3/2, b -> -1/2}}},
(* Not hypergeometric, but q = E/(1 + 1/n)^n = 1 + 1/(2n) + O(n^-2): h = 1/2, diverges. *)
{"gauss-28", "GaussTest", Hold[n^n/(n! E^n)], n, {}, False, True, {}},
(* q = 1 + 1/n + O(n^-2): h = 1, diverges (~ 1/(Sqrt[2 Pi] n)). *)
{"gauss-29", "GaussTest", Hold[n^n/(n! E^n Sqrt[n])], n, {}, False, True, {}},
(* q = (1 + 1/n)^(n + 3/2)/E = 1 + 1/n + O(n^-2): h = 1, diverges (~ Sqrt[2 Pi]/n). *)
{"gauss-30", "GaussTest", Hold[n! E^n/n^(n + 3/2)], n, {}, False, True, {}},
(* q = (1 + 1/n)^(n+2)/E = 1 + 3/(2n) + O(n^-2): h = 3/2, converges. *)
{"gauss-31", "GaussTest", Hold[n! E^n/n^(n + 2)], n, {}, True, True, {}},
(* One-signed negative; h = 1: diverges. *)
{"gauss-32", "GaussTest", Hold[-1/n], n, {}, False, True, {}},
(* One-signed negative; h = 3/2: converges. *)
{"gauss-33", "GaussTest", Hold[-Binomial[2 n, n]/(4^n n)], n, {}, True, True, {}},
(* Alternating: not one-signed -> unevaluated.  Truth: converges absolutely. *)
{"gauss-34", "GaussTest", Hold[(-1)^n/n^2], n, {}, True, False, {}},
(* Complex x: not one-signed -> unevaluated.  Truth: Dirichlet on the circle, harmonic at 1. *)
{"gauss-35", "GaussTest", Hold[x^n/n], n, {}, Abs[x] <= 1 && x != 1, False, {{x -> 1/2}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}}},
(* Positive, q oscillates near 3 and 1/3: no expansion 1 + h/n -> inapplicable.  Truth: <= 3/n^2, converges. *)
{"gauss-36", "GaussTest", Hold[(2 + (-1)^n)/n^2], n, {}, True, False, {}},
(* Positive (n^2 + n Sin[n] >= n^2 - n); q = 1 + (2 + Sin[n+1] - Sin[n])/n + O(n^-2): the 1/n coefficient oscillates, no h -> inapplicable.  Truth: <= 1/(n^2 - n), converges. *)
{"gauss-37", "GaussTest", Hold[1/(n^2 + n Sin[n])], {n, 2, Infinity}, {}, True, False, {}},
(* q = 1 + 1/(2 Sqrt[n]) + ...: not of the form 1 + h/n + O(n^(-1-d)) -> inapplicable.  Truth: converges. *)
{"gauss-38", "GaussTest", Hold[E^(-Sqrt[n])], n, {}, True, False, {}},
(* q = 2, not 1 + h/n + O(n^(-1-d)) -> inapplicable.  Truth: geometric, converges. *)
{"gauss-39", "GaussTest", Hold[2^(-n)], n, {}, True, False, {}},
(* n^(1/Log[n]) = E, so the term is 1/(E n): q = 1 + 1/n exactly, h = 1, diverges. *)
{"gauss-40", "GaussTest", Hold[1/n^(1 + 1/Log[n])], {n, 2, Infinity}, {}, False, True, {}},
(* -1 < a < 0: negative terms, h = 1 - a > 1: converges. *)
{"gauss-41", "GaussTest", Hold[Pochhammer[a, n]/n!], n, {Assumptions -> -1 < a < 0}, True, True, {}},
(* a > 0: h = 1 - a < 1 for every a: divergent everywhere (conclusive). *)
{"gauss-42", "GaussTest", Hold[Pochhammer[a, n]/n!], n, {Assumptions -> a > 0}, False, True, {}},
(* q = (2n+1)(2n+2)/(n+1)^2 -> 4: inapplicable.  Truth: ratio test 1/4, converges. *)
{"gauss-43", "GaussTest", Hold[1/Binomial[2 n, n]], n, {}, True, False, {}},
(* k > 0: q = (n+1+k)/(n+1), h = k; k = 1 divergent. *)
{"gauss-44", "GaussTest", Hold[1/Binomial[n + k, k]], n, {Assumptions -> k > 0}, k > 1, True, {{k -> 2}, {k -> 1}, {k -> 1/2}, {k -> 3}}},
(* q = (n^2 + n + 1)/(n^2 - n + 1) = 1 + 2/n + O(n^-2): h = 2, converges. *)
{"gauss-45", "GaussTest", Hold[1/(n^2 - n + 1)], n, {}, True, True, {}},
(* q = 1 + 1/n + O(n^-2): h = 1, diverges (Raabe would be inconclusive). *)
{"gauss-46", "GaussTest", Hold[n/(n^2 + 1)], n, {}, False, True, {}},
(* q = (n/(n+1))^(1/2) ((n+2)/(n+1))^(3/2) = 1 + 1/n + O(n^-2): h = 1, diverges. *)
{"gauss-47", "GaussTest", Hold[Sqrt[n]/(n + 1)^(3/2)], n, {}, False, True, {}},
(* Real p: the Log factor puts 1/(n Log[n]) into q - 1 - p/n for every p -> inapplicable.  Truth: p > 1. *)
{"gauss-48", "GaussTest", Hold[1/(n^p Log[n])], {n, 2, Infinity}, {Assumptions -> Element[p, Reals]}, p > 1, False, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 3/2}}},
(* 2F1(1/2, 1/2; 1; 1): h = 1 + 1 - 1/2 - 1/2 = 1, diverges. *)
{"gauss-49", "GaussTest", Hold[Pochhammer[1/2, n]^2/(Pochhammer[1, n] n!)], n, {}, False, True, {}},
(* 2F1(1/2, 1/2; 2; 1): h = 2, converges. *)
{"gauss-50", "GaussTest", Hold[Pochhammer[1/2, n]^2/(Pochhammer[2, n] n!)], n, {}, True, True, {}},
(* Pochhammer[-1/2,n] < 0 for n >= 1: one-signed negative; h = 1 + 1/2 = 3/2, converges. *)
{"gauss-51", "GaussTest", Hold[Pochhammer[-1/2, n]/n!], n, {}, True, True, {}},
(* Pochhammer[-3/2,n] > 0 for n >= 2; h = 1 + 3/2 = 5/2, converges. *)
{"gauss-52", "GaussTest", Hold[Pochhammer[-3/2, n]/n!], n, {}, True, True, {}},
(* q = (1 + 1/n)^(3/2) (1 + e_(n+1))/(1 + e_n), e_n = Log[n]/n^(3/2): the e-quotient is 1 + O(Log[n] n^(-5/2)), so h = 3/2 with an O(n^-2) remainder: converges. *)
{"gauss-53", "GaussTest", Hold[1/(n^(3/2) + Log[n])], n, {}, True, True, {}},
(* Assumption 1/2 < p < 1: h = p < 1 everywhere, diverges. *)
{"gauss-54", "GaussTest", Hold[1/n^p], n, {Assumptions -> 1/2 < p < 1}, False, True, {}}
}
