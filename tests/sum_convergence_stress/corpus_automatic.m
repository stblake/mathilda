(* tests/sum_convergence_stress/corpus_automatic.m

   Stress records for SumConvergence with Method -> Automatic.  Record format and
   grading: tests/sum_convergence_stress/prelude.m.  Every truth below is derived
   by hand from a classical theorem (the comment above each record); none was
   read off Mathilda. *)
{
(* Power series, radius 1; on |x| = 1 the term is O(1/n^2): absolute convergence on the whole closed disk. *)
{"auto-01", Automatic, Hold[x^n/n^2], n, {}, Abs[x] <= 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> (3 + 4 I)/5}, {x -> 2}, {x -> 1/2}}},
(* Radius 1.  |x| = 1, x != 1: Dirichlet (partial sums of x^n bounded, n^(-1/2) decreasing to 0).  x = 1: p-series p = 1/2 diverges. *)
{"auto-02", Automatic, Hold[x^n/Sqrt[n]], n, {}, Abs[x] <= 1 && x != 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 2}, {x -> 1/2}}},
(* Put y = x^3: Sum y^n/n converges iff |y| <= 1 && y != 1, i.e. |x| <= 1 and x is not a cube root of unity (x = -1 gives the alternating harmonic series). *)
{"auto-03", Automatic, Hold[x^(3 n)/n], n, {}, Abs[x] <= 1 && x^3 != 1, True, {{x -> 1}, {x -> (-1)^(2/3)}, {x -> -(-1)^(1/3)}, {x -> -1}, {x -> I}, {x -> 1/2}, {x -> 2}}},
(* Ratio test radius 1; on |x| = 1 the term has modulus n, so the term test fails everywhere on the circle. *)
{"auto-04", Automatic, Hold[n x^n], n, {}, Abs[x] < 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 1/2}, {x -> 2}}},
(* Real x: |x| < 1 by ratio; x = -1 Leibniz; x = 1 harmonic; |x| > 1 term grows. *)
{"auto-05", Automatic, Hold[x^n/n], n, {Assumptions -> Element[x, Reals]}, -1 <= x < 1, True, {{x -> -1}, {x -> 1}, {x -> 1/2}, {x -> -2}, {x -> 2}}},
(* |x| < 1 always; |x| = 1, x != 1: Dirichlet iff n^-p -> 0, i.e. Re[p] > 0 (|term| = n^-Re[p] >= 1 otherwise; Delta n^-p = O(n^(-Re p - 1)) summable); x = 1: Re[p] > 1. *)
{"auto-06", Automatic, Hold[x^n/n^p], n, {}, Abs[x] < 1 || (Abs[x] == 1 && x != 1 && Re[p] > 0) || (x == 1 && Re[p] > 1), True, {{x -> 1, p -> 1}, {x -> 1, p -> 2}, {x -> -1, p -> 0}, {x -> -1, p -> 1/2}, {x -> I, p -> I}, {x -> I, p -> 1 + I}, {x -> 1/2, p -> -5}, {x -> 2, p -> 10}}},
(* As auto-06 with p > 0: every boundary point but x = 1 converges (Dirichlet); x = 1 needs p > 1. *)
{"auto-07", Automatic, Hold[x^n/n^p], n, {Assumptions -> p > 0}, Abs[x] <= 1 && (x != 1 || p > 1), True, {{x -> 1, p -> 1}, {x -> 1, p -> 2}, {x -> -1, p -> 1/10}, {x -> I, p -> 1/2}, {x -> 2, p -> 5}, {x -> 1/2, p -> 1/100}}},
(* |term| = Log[n]^Re[q]/n^Re[p].  Re p = 1: Euler-Maclaurin (f' = O(n^-2 Log^q) integrable) reduces to Int u^q E^(-I Im[p] u) du (u = Log x): Im p = 0 needs Re q < -1; Im p != 0 converges iff u^q -> 0, i.e. Re q < 0 (Dirichlet integral). *)
{"auto-08", Automatic, Hold[Log[n]^q/n^p], n, {}, Re[p] > 1 || (Re[p] == 1 && Im[p] == 0 && Re[q] < -1) || (Re[p] == 1 && Im[p] != 0 && Re[q] < 0), True, {{p -> 1, q -> -2}, {p -> 1, q -> -1}, {p -> 1, q -> -1 + I}, {p -> 1 + I, q -> -1/2}, {p -> 1 + I, q -> 0}, {p -> 2, q -> 5}, {p -> 1/2, q -> -10}}},
(* Integral test / Cauchy condensation: Int du/u^p (u = Log x) converges iff Re[p] > 1; at Re p = 1, Im p != 0 the antiderivative u^(1-p)/(1-p) oscillates without limit. *)
{"auto-09", Automatic, Hold[1/(n Log[n]^p)], n, {}, Re[p] > 1, True, {{p -> 1}, {p -> 2}, {p -> 1 + I}, {p -> 1/2}, {p -> 3/2 + I}}},
(* Bertrand depth 2: substitute v = Log[Log[x]]: Int dv/v^p, converges iff Re[p] > 1. *)
{"auto-10", Automatic, Hold[1/(n Log[n] Log[Log[n]]^p)], n, {}, Re[p] > 1, True, {{p -> 1}, {p -> 2}, {p -> 1 + I}, {p -> 0}, {p -> 3/2 - I}}},
(* Real Bertrand scale: p > 1 converges, p < 1 diverges; p = 1 is 1/(n Log[n]^q), condensation: q > 1. *)
{"auto-11", Automatic, Hold[1/(n^p Log[n]^q)], n, {Assumptions -> p > 0 && Element[q, Reals]}, p > 1 || (p == 1 && q > 1), True, {{p -> 1, q -> 1}, {p -> 1, q -> 2}, {p -> 1, q -> 1/2}, {p -> 2, q -> -5}, {p -> 1/2, q -> 10}}},
(* Stirling: Binomial[2n, n] ~ 4^n/Sqrt[Pi n], so the term ~ 1/(Pi n): Gauss h = 1, diverges. *)
{"auto-12", Automatic, Hold[Binomial[2 n, n]^2/16^n], n, {}, False, True, {}},
(* Term ~ 1/(Sqrt[Pi] n^(3/2)): Gauss h = 3/2 > 1. *)
{"auto-13", Automatic, Hold[Binomial[2 n, n]/(n 4^n)], n, {}, True, True, {}},
(* Stirling: (3n)!/(n!^3 27^n) ~ Sqrt[6 Pi n]/(2 Pi n)^(3/2) = Sqrt[3]/(2 Pi n): Gauss h = 1, diverges. *)
{"auto-14", Automatic, Hold[(3 n)!/(n!^3 27^n)], n, {}, False, True, {}},
(* Amplitude ~ Sqrt[3]/(2 Pi n), decreasing (ratio (3n+1)(3n+2)/(9 (n+1)^2) < 1): radius 1, Dirichlet on |x| = 1 except x = 1. *)
{"auto-15", Automatic, Hold[x^n (3 n)!/(n!^3 27^n)], n, {}, Abs[x] <= 1 && x != 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 2}, {x -> 1/2}}},
(* Pochhammer[a, n]/n! ~ n^(a-1)/Gamma[a]: converges iff Re[a] < 0; a = 0 gives zero terms; Re a = 0, a != 0 gives |term| ~ 1/(|Gamma[a]| n), diverges. *)
{"auto-16", Automatic, Hold[Pochhammer[a, n]/n!], n, {}, Re[a] < 0 || a == 0, True, {{a -> 0}, {a -> -1}, {a -> 1}, {a -> I}, {a -> -1/2}, {a -> 1/2}, {a -> -1/2 + 3 I}}},
(* Gauss: 2F1(1/3, 2/3; 3/2; 1) terms ~ n^(a+b-c-1) = n^(-3/2) (c - a - b = 1/2 > 0). *)
{"auto-17", Automatic, Hold[Pochhammer[1/3, n] Pochhammer[2/3, n]/(n! Pochhammer[3/2, n])], n, {}, True, True, {}},
(* Gamma[n + a]/Gamma[n + b] = n^(a-b) (1 + O(1/n)): absolute convergence iff Re[b - a] > 1, otherwise n^s with Re s >= -1 diverges. *)
{"auto-18", Automatic, Hold[Gamma[n + a]/Gamma[n + b]], n, {}, Re[b - a] > 1, True, {{a -> 0, b -> 2}, {a -> 0, b -> 1}, {a -> I, b -> 1 + I}, {a -> 1/2, b -> 2 + I}, {a -> 1, b -> 0}}},
(* Stirling: n^n/n! ~ E^n/Sqrt[2 Pi n], decreasing amplitude after scaling: radius 1/E, every boundary point but 1/E (Dirichlet). *)
{"auto-19", Automatic, Hold[n^n x^n/n!], n, {}, Abs[x] <= 1/E && x != 1/E, True, {{x -> 1/E}, {x -> -1/E}, {x -> I/E}, {x -> 1}, {x -> 1/10}}},
(* Binomial[a, n] = (-1)^n c_n, c_n = Pochhammer[-a, n]/n! ~ n^(-a-1)/Gamma[-a], c_(n+1)/c_n = 1 - (a+1)/(n+1): Dirichlet (Leibniz) iff Re[a] > -1; else |term| does not tend to 0. *)
{"auto-20", Automatic, Hold[Binomial[a, n]], n, {}, Re[a] > -1, True, {{a -> -1}, {a -> 0}, {a -> -1 + I}, {a -> -1/2}, {a -> -2}, {a -> 3}, {a -> I}}},
(* Leibniz: 1/Log[n] decreases to 0. *)
{"auto-21", Automatic, Hold[(-1)^n/Log[n]], n, {}, True, True, {}},
(* (-1)^n/(Sqrt[n] + (-1)^n) = (-1)^n/Sqrt[n] - 1/n + O(n^(-3/2)): convergent + divergent + absolutely convergent. Terms -> 0 yet diverge. *)
{"auto-22", Automatic, Hold[(-1)^n/(Sqrt[n] + (-1)^n)], n, {}, False, True, {}},
(* Leibniz series plus the harmonic series: diverges. *)
{"auto-23", Automatic, Hold[(-1)^n/Sqrt[n] + 1/n], n, {}, False, True, {}},
(* Im a != 0: one exponential grows.  Real a off 2 Pi Z: both E^(+-I a n) have bounded partial sums (Dirichlet, any complex b).  a in 2 Pi Z: term Sin[b]/n, converges iff Sin[b] == 0 iff b in Pi Z. *)
{"auto-24", Automatic, Hold[Sin[a n + b]/n], n, {}, Im[a] == 0 && (NotElement[a/(2 Pi), Integers] || Element[b/Pi, Integers]), True, {{a -> 1, b -> 2}, {a -> 0, b -> 1}, {a -> 0, b -> Pi}, {a -> 2 Pi, b -> 0}, {a -> 2 Pi, b -> 1}, {a -> Pi, b -> 1}, {a -> I, b -> 0}, {a -> 1, b -> I}, {a -> -4 Pi, b -> -Pi}}},
(* Real a: Dirichlet unless E^(I a) = 1 (a in 2 Pi Z gives 1/n); Im a != 0: Cos grows exponentially. *)
{"auto-25", Automatic, Hold[Cos[a n]/n], n, {}, Im[a] == 0 && NotElement[a/(2 Pi), Integers], True, {{a -> 0}, {a -> 2 Pi}, {a -> -2 Pi}, {a -> Pi}, {a -> 1}, {a -> I}}},
(* |E^(I theta n)| = E^(-Im[theta] n): Im > 0 geometric, Im < 0 grows; Im = 0: Dirichlet unless theta in 2 Pi Z (harmonic). *)
{"auto-26", Automatic, Hold[E^(I theta n)/n], n, {}, Im[theta] > 0 || (Im[theta] == 0 && NotElement[theta/(2 Pi), Integers]), True, {{theta -> 0}, {theta -> 2 Pi}, {theta -> 1}, {theta -> I}, {theta -> -I}, {theta -> Pi}, {theta -> 1 - I}, {theta -> 1 + I}}},
(* Dirichlet (Sin[n] bounded partial sums, n^-p of bounded variation) iff n^-p -> 0 iff Re[p] > 0; else |Sin[n]| > 1/2 infinitely often with |n^-p| >= 1. *)
{"auto-27", Automatic, Hold[Sin[n]/n^p], n, {}, Re[p] > 0, True, {{p -> 0}, {p -> 1/2}, {p -> 1/10}, {p -> I}, {p -> -1}, {p -> 1 + I}}},
(* Mod[n, 4] runs 1, 2, 3, 0 with mean 3/2: the coefficient is periodic of mean 0, so Dirichlet. *)
{"auto-28", Automatic, Hold[(Mod[n, 4] - 3/2)/n], n, {}, True, True, {}},
(* Periodic coefficient of mean 1 (values 1, 2, 0): comparable to the harmonic series. *)
{"auto-29", Automatic, Hold[Mod[n, 3]/n], n, {}, False, True, {}},
(* Sin[n]^3 = (3 Sin[n] - Sin[3 n])/4: zero mean, both pieces Dirichlet. *)
{"auto-30", Automatic, Hold[Sin[n]^3/n], n, {}, True, True, {}},
(* Sin[n] Sin[n + 1] = (Cos[1] - Cos[2 n + 1])/2: the mean Cos[1]/2 != 0 survives, harmonic part diverges. *)
{"auto-31", Automatic, Hold[Sin[n] Sin[n + 1]/n], n, {}, False, True, {}},
(* Cos[Pi n/2]^2 is 1 for even n and 0 for odd n: Sum over even n of 1/n diverges. *)
{"auto-32", Automatic, Hold[Cos[Pi n/2]^2/n], n, {}, False, True, {}},
(* (-1)^n Cos[Pi n] = (-1)^(2 n) = 1: the harmonic series. *)
{"auto-33", Automatic, Hold[(-1)^n Cos[Pi n]/n], n, {}, False, True, {}},
(* (-1)^(n(n+1)/2) runs -1, -1, 1, 1 (period 4, mean 0): Dirichlet. *)
{"auto-34", Automatic, Hold[(-1)^(n (n + 1)/2)/n], n, {}, True, True, {}},
(* E^(I Pi n^2/2) is 1 for even n (n^2/2 = 2 k^2) and I for odd n (n^2 = 8 j + 1): mean (1 + I)/2 != 0, diverges. *)
{"auto-35", Automatic, Hold[E^(I Pi n^2/2)/n], n, {}, False, True, {}},
(* Euler-Maclaurin (f'' = O(n^(-a-1)), boundary terms -> 0 for a > 0) makes the sum equivalent to Int Sin[Sqrt[x]] x^-a dx = 2 Int Sin[u] u^(1-2a) du: converges iff a > 1/2; a <= 0 fails the term test. *)
{"auto-36", Automatic, Hold[Sin[Sqrt[n]]/n^a], n, {Assumptions -> Element[a, Reals]}, a > 1/2, True, {{a -> 1/2}, {a -> 1}, {a -> 3/4}, {a -> 1/4}, {a -> 0}, {a -> -1}}},
(* u = x^(1/3): Int E^(I x^(1/3)) x^-b dx = 3 Int E^(I u) u^(2-3b) du converges iff b > 2/3; Euler-Maclaurin (second order) makes sum and integral equivalent for b > -1/3; b <= 0 fails the term test. *)
{"auto-37", Automatic, Hold[E^(I n^(1/3))/n^b], n, {Assumptions -> Element[b, Reals]}, b > 2/3, True, {{b -> 2/3}, {b -> 1}, {b -> 7/10}, {b -> 1/2}, {b -> 0}}},
(* f' = O(1/x^2) integrable, so the sum behaves as Int Cos[Log[x]]/x dx = Int Cos[u] du, which diverges. *)
{"auto-38", Automatic, Hold[Cos[Log[n]]/n], n, {}, False, True, {}},
(* n^(I t)/n = n^s with s = I t - 1, Re s = -1 - Im[t]: converges iff Re s < -1 iff Im[t] > 0 (Re s = -1, Im s != 0 diverges: Int x^s dx oscillates). *)
{"auto-39", Automatic, Hold[n^(I t)/n], n, {}, Im[t] > 0, True, {{t -> 0}, {t -> 1}, {t -> I}, {t -> -I}, {t -> 1 + I}, {t -> -I/2}}},
(* Euler-Maclaurin (f' = O(1/(x^2 Log x))): equivalent to Int Sin[u]/u du (u = Log x), which converges. *)
{"auto-40", Automatic, Hold[Sin[Log[n]]/(n Log[n])], n, {}, True, True, {}},
(* Van der Corput second-derivative test on [N, 2N]: f'' ~ N^(-1/2) gives |Sum E^(I n^(3/2))| << N^(3/4); partial summation with 1/n: block contribution << N^(-1/4), summable over dyadic blocks. *)
{"auto-41", Automatic, Hold[Sin[n^(3/2)]/n], n, {}, True, True, {}},
(* HarmonicNumber[n] ~ Log[n]: term ~ 1/(n Log[n]^2), Bertrand converges. *)
{"auto-42", Automatic, Hold[1/(n HarmonicNumber[n]^2)], n, {}, True, True, {}},
(* HarmonicNumber[n] - Log[n] - EulerGamma = 1/(2n) - 1/(12 n^2) + ...: positive, ~ 1/(2n), diverges. *)
{"auto-43", Automatic, Hold[HarmonicNumber[n] - Log[n] - EulerGamma], n, {}, False, True, {}},
(* Zeta[n] - 1 = 2^-n (1 + (2/3)^n + ...): term ~ (x/2)^n; on |x| = 2 the modulus tends to 1. *)
{"auto-44", Automatic, Hold[(Zeta[n] - 1) x^n], n, {}, Abs[x] < 2, True, {{x -> 2}, {x -> -2}, {x -> 2 I}, {x -> 1}, {x -> -1 + I}, {x -> 3}}},
(* Binet: Fibonacci[n] x^n = ((GoldenRatio x)^n - (psi x)^n)/Sqrt[5], |psi| = 1/GoldenRatio: radius 1/GoldenRatio, and on the circle the modulus tends to 1/Sqrt[5]. *)
{"auto-45", Automatic, Hold[Fibonacci[n] x^n], n, {}, Abs[x] < 2/(1 + Sqrt[5]), True, {{x -> 2/(1 + Sqrt[5])}, {x -> -2/(1 + Sqrt[5])}, {x -> 1/2}, {x -> I/2}, {x -> 1}}},
(* Leibniz: Prime[n] increases to Infinity. *)
{"auto-46", Automatic, Hold[(-1)^n/Prime[n]], n, {}, True, True, {}},
(* Prime[n] ~ n Log[n]: term ~ 1/(n Log[n]^2), Bertrand converges. *)
{"auto-47", Automatic, Hold[1/(Prime[n] Log[n])], n, {}, True, True, {}},
(* |term| = E^(-Re[a] n^2 + Re[b] n): Re a > 0 converges; Re a < 0 diverges; Re a = 0: geometric in E^(Re b), converges iff Re[b] < 0 (modulus 1 at Re b = 0). *)
{"auto-48", Automatic, Hold[Exp[-a n^2 + b n]], n, {}, Re[a] > 0 || (Re[a] == 0 && Re[b] < 0), True, {{a -> 1, b -> 100}, {a -> I, b -> -1}, {a -> 0, b -> -1}, {a -> 0, b -> 0}, {a -> I, b -> I}, {a -> -1, b -> -100}, {a -> 0, b -> 1}}},
(* (1 + 1/n)^(n^2) = Exp[n - 1/2 + 1/(3n) - ...] ~ E^(-1/2) E^n: radius 1/E, modulus -> E^(-1/2) on the circle. *)
{"auto-49", Automatic, Hold[(1 + 1/n)^(n^2) x^n], n, {}, Abs[x] < 1/E, True, {{x -> 1/E}, {x -> -1/E}, {x -> I/E}, {x -> 1/10}, {x -> 1}}},
(* Stirling: n^n/(n! E^n) ~ 1/Sqrt[2 Pi n]: diverges (ratio test inconclusive, Raabe 1/2). *)
{"auto-50", Automatic, Hold[n^n/(n! E^n)], n, {}, False, True, {}},
(* Pi/2 - ArcTan[n] = ArcTan[1/n] ~ 1/n. *)
{"auto-51", Automatic, Hold[Pi/2 - ArcTan[n]], n, {}, False, True, {}},
(* Log[1 + 1/n] - 1/n = -1/(2 n^2) + O(n^-3). *)
{"auto-52", Automatic, Hold[Log[1 + 1/n] - 1/n], n, {}, True, True, {}},
(* n Sin[1/n] - 1 = -1/(6 n^2) + O(n^-4). *)
{"auto-53", Automatic, Hold[n Sin[1/n] - 1], n, {}, True, True, {}},
(* n^(1/n) - 1 = Log[n]/n + O(Log[n]^2/n^2): diverges (compare with 1/n). *)
{"auto-54", Automatic, Hold[n^(1/n) - 1], n, {}, False, True, {}},
(* E - (1 + 1/n)^n = E/(2n) + O(n^-2). *)
{"auto-55", Automatic, Hold[E - (1 + 1/n)^n], n, {}, False, True, {}},
(* Eventually 1/n. *)
{"auto-56", Automatic, Hold[UnitStep[n - 100]/n], n, {}, False, True, {}},
(* Even n: 1/n; odd n: Max[1/n^2, -1/n] = 1/n^2.  The even terms alone diverge. *)
{"auto-57", Automatic, Hold[Max[1/n^2, (-1)^n/n]], n, {}, False, True, {}},
(* Eventually (n > 10) the term is 1/n^2; the finitely many early terms n are irrelevant. *)
{"auto-58", Automatic, Hold[Piecewise[{{1/n^2, n > 10}}, n]], n, {}, True, True, {}},
(* Cos[n]^2 = (1 + Cos[2 n])/2: the Cos[2 n] n^-p part converges for Re p > 0 (Dirichlet), the 1/(2 n^p) part iff Re[p] > 1; Re p <= 0 fails the term test. *)
{"auto-59", Automatic, Hold[Cos[n]^2/n^p], n, {}, Re[p] > 1, True, {{p -> 1}, {p -> 2}, {p -> 1 + I}, {p -> 1/2}, {p -> 3/2 - I}, {p -> 0}}},
(* Every term from n = 1 on must be defined: a pole at n = |a| iff a is a nonzero integer; otherwise the term is ~ 1/n^2. *)
{"auto-60", Automatic, Hold[1/(n^2 - a^2)], {n, 1, Infinity}, {}, NotElement[a, Integers] || a == 0, True, {{a -> 0}, {a -> 1}, {a -> -2}, {a -> 1/2}, {a -> I}}},
(* Over all integers: a pole at n = -a iff a is an integer; both tails ~ 1/n^2. *)
{"auto-61", Automatic, Hold[1/(n + a)^2], {n, -Infinity, Infinity}, {}, NotElement[a, Integers], True, {{a -> 0}, {a -> -3}, {a -> 1/2}, {a -> I}, {a -> 1 + I}}},
(* Both tails are the same Gaussian: |term| = E^(-Re[a] n^2), converges iff Re[a] > 0 (modulus 1 at Re a = 0). *)
{"auto-62", Automatic, Hold[Exp[-a n^2]], {n, -Infinity, Infinity}, {}, Re[a] > 0, True, {{a -> 1}, {a -> 0}, {a -> I}, {a -> -1}, {a -> 2 + I}}},
(* n = -m: x^(-m)/(-m) = -(1/x)^m/m, converges iff |1/x| <= 1 && 1/x != 1. *)
{"auto-63", Automatic, Hold[x^n/n], n, {Direction -> -1}, Abs[x] >= 1 && x != 1, True, {{x -> 1}, {x -> -1}, {x -> 2}, {x -> I}, {x -> 1/2}}},
(* n = -m: 2^(-m) m^5 (sign irrelevant), geometric decay. *)
{"auto-64", Automatic, Hold[2^n n^5], n, {Direction -> -1}, True, True, {}},
(* The n = 1 term is 1/(1 Log[1]^2) = 1/0: undefined, so the sum from 1 fails although the tail converges. *)
{"auto-65", Automatic, Hold[1/(n Log[n]^2)], {n, 1, Infinity}, {}, False, True, {}},
(* From n = 2 every term is defined (Log[2] != 0) and Bertrand gives convergence. *)
{"auto-66", Automatic, Hold[1/(n Log[n]^2)], {n, 2, Infinity}, {}, True, True, {}},
(* Separable, absolute: Sum n^-p and Sum m^-q both need real part > 1. *)
{"auto-67", Automatic, Hold[1/(n^p m^q)], {n, m}, {}, Re[p] > 1 && Re[q] > 1, True, {{p -> 2, q -> 2}, {p -> 1, q -> 2}, {p -> 2, q -> 1 + I}, {p -> 3/2 + I, q -> 5}, {p -> 1/2, q -> 1/2}}},
(* Homogeneous of degree 2 in d = 2 variables, |term| = (n^2 + m^2)^-Re[s]: integral criterion 2 Re[s] > 2. *)
{"auto-68", Automatic, Hold[1/(n^2 + m^2)^s], {n, m}, {}, Re[s] > 1, True, {{s -> 1}, {s -> 2}, {s -> 1 + I}, {s -> 3/2}, {s -> 1/2}}},
(* Sum of pure powers: Int Int (x^2 + y^3)^-s converges iff Re[s] > 1/2 + 1/3 (scaling x = t^(1/2), y = t^(1/3)); equality diverges logarithmically. *)
{"auto-69", Automatic, Hold[1/(n^2 + m^3)^s], {n, m}, {}, Re[s] > 5/6, True, {{s -> 5/6}, {s -> 1}, {s -> 1/2}, {s -> 5/6 + I}, {s -> 7/8}}},
(* Positive definite quadratic form, homogeneous degree 2, exponent 3/2: 2 (3/2) = 3 > d = 2. *)
{"auto-70", Automatic, Hold[1/(n^2 + n m + m^2)^(3/2)], {n, m}, {}, True, True, {}},
(* Three variables: 2 (3/2) = 3 is not > d = 3 (lattice-point count r^2 dr / r^3 = dr/r diverges). *)
{"auto-71", Automatic, Hold[1/(n^2 + m^2 + k^2)^(3/2)], {n, m, k}, {}, False, True, {}},
(* Dirichlet approximation: |n - k Pi| < 1/k for infinitely many n, so |Sin[n]| < Pi/n roughly and the term is >= 1/Pi^2 infinitely often: the term test fails. *)
{"auto-72", Automatic, Hold[1/(n^2 Sin[n]^2)], n, {}, False, True, {}},
(* Flint Hills series: convergence is equivalent to an unproven bound on the irrationality measure of Pi (Alekseyev 2011). Open. *)
{"auto-73", Automatic, Hold[1/(n^3 Sin[n]^2)], n, {}, Open, False, {}},
(* Convergence of Sum MoebiusMu[n]/n^s at s = 3/4 implies 1/Zeta analytic on Re s > 3/4 (zero-free region beyond what is proved), and follows from the Riemann hypothesis. Open. *)
{"auto-74", Automatic, Hold[MoebiusMu[n]/n^(3/4)], n, {}, Open, False, {}}
}
