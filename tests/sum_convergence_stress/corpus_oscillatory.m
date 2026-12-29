(* tests/sum_convergence_stress/corpus_oscillatory.m

   Stress records for the oscillatory named tests of SumConvergence:
   "DirichletTest" (alias "DedekindTest"), "AbelTest", "EulerMaclaurinTest"
   and "VanDerCorputTest".  Record format and grading: prelude.m.

   Method semantics assumed for `applies` (docs/spec/builtins/calculus.md):
   - Dirichlet/Dedekind and Abel only PROVE convergence.  Where they prove
     nothing for any parameter value (amplitude never -> 0; cofactor series
     divergent everywhere), or where their preconditions fail, the input
     stays unevaluated: applies = False, whatever the truth.
   - Abel's factor b must tend to a finite NONZERO limit (smooth, eventually
     monotone): unbounded factors and factors tending to 0 are not Abel
     factors here.
   - Euler-Maclaurin needs f smooth in real n (no (-1)^n, Mod, Prime, Abs,
     Floor) with Integral |f'| < oo; there it is an iff with the integral.
   - Van der Corput: phase c n^e + d (c real nonzero, e > 0 non-integer) or
     c n Log[n]; amplitude ~ C n^-alpha Log[n]^beta.  0 < e < 1: converges
     iff alpha > 1 - e or (alpha = 1 - e and beta < 0) -- exact.
     1 < e < 2: alpha > e/2;  2 < e < 3: alpha > (e + 3)/6;  n Log[n]:
     alpha > 1/2 -- sufficient only; alpha <= 0 diverges; the gap stays
     unevaluated (so applies = False there even when the truth is known).
   - Parametric records: the inconclusive region is completed by Automatic;
     applies = True only where the specification says Automatic decides it
     (sinusoids of symbolic frequency, unimodular bases G^n with an
     amplitude, x^n n^-p, Log[n]^q/n^p, the exact van der Corput tier
     0 < e < 1).  Where that is in doubt the parameter is restricted by
     Assumptions so that the method's own region covers it.

   Tools used in the derivations:
   - Dirichlet/Dedekind: Sum a_n b_n converges if the partial sums of a_n
     are bounded and b_n -> 0 with bounded variation.  Sum_(n<=N) Sin/Cos[a n
     + b] and G^n (|G| = 1, G != 1) are bounded iff a/(2 Pi) is not an
     integer (resp. G != 1); a periodic sequence has bounded partial sums
     iff its mean over a period is 0.
   - Term test: Sin/Cos[phi(n)] does not tend to 0 when phi(n) mod Pi has a
     non-trivial limit set (phi(n+1) - phi(n) -> 0 or sweeps slowly through
     every residue): used for Sin[n], Sin[Sqrt[n]], Sin[n^(3/2)],
     Sin[n Log[n]]; Weyl equidistribution for Sin[n^2].
   - Euler-Maclaurin: |f(n) - Int_n^(n+1) f| <= Int_n^(n+1) |f'|, so with
     Integral |f'| < oo the series and the integral converge together.
   - Van der Corput's lemma (Titchmarsh 4.8) for 0 < e < 1; the second and
     third derivative tests (Titchmarsh 5.9, 5.11) by dyadic blocks; the
     exponent pairs (2/7, 4/7) = B A^2 B (0, 1) and (1/14, 11/14) = A^2 B
     (0, 1): Sum_(N<n<=2N) e(f(n)) << (f')^k N^l for monomial phases, with
     partial summation against the amplitude.
   - Stationary windows (divergence for 1 < e < 2 and for n Log[n]): with
     f = phi/(2 Pi), f'(x_m) = m an integer and the window |n - x_m| <=
     delta f''(x_m)^(-1/2), e(f(n)) = e(f(x_m) - m x_m) e(O(delta^2)) since
     e(m n) = 1, so the window sum has modulus >> f''(x_m)^(-1/2) A(x_m).
     For phi = n^e (1 < e < 2) that is x_m^(1 - e/2 - alpha) Log^beta; for
     phi = n Log[n] it is x_m^(1/2 - alpha) Log^beta.  If it does not tend
     to 0 the Cauchy criterion fails: divergent.  (This argument needs
     E^(I phi); for Sin/Cos the two conjugate windows could cancel, so no
     such Sin/Cos record is included.)
*)
{
(* ===================== DirichletTest / DedekindTest ===================== *)
(* Sin[n]: a = 1, 1/(2 Pi) not an integer, bounded partial sums; amplitude 1/n decreasing to 0: converges. *)
{"dirichlet-01", "DirichletTest", Hold[Sin[n]/n], n, {}, True, True, {}},
(* Cos[n] bounded partial sums; 1/Log[n] decreasing to 0 (all terms defined from n = 2): converges. *)
{"dirichlet-02", "DirichletTest", Hold[Cos[n]/Log[n]], {n, 2, Infinity}, {}, True, True, {}},
(* Sin[n] with amplitude n^(-1/2) -> 0 monotone: converges (conditionally; |term| ~ n^(-1/2)). *)
{"dirichlet-03", "DirichletTest", Hold[Sin[n]/Sqrt[n]], n, {}, True, True, {}},
(* Phase shift b = 1 does not matter: Sum Cos[n + 1] bounded, 1/n -> 0: converges. *)
{"dirichlet-04", "DirichletTest", Hold[Cos[n + 1]/n], n, {}, True, True, {}},
(* a = Pi/3: a/(2 Pi) = 1/6, period 6, Sin over a period sums to 0: converges. *)
{"dirichlet-05", "DirichletTest", Hold[Sin[Pi n/3]/n], n, {}, True, True, {}},
(* Cos[Pi n/3] over n = 1..6: 1/2, -1/2, -1, -1/2, 1/2, 1 -> mean 0; 1/Log[n] -> 0 monotone: converges. *)
{"dirichlet-06", "DirichletTest", Hold[Cos[Pi n/3]/Log[n]], n, {}, True, True, {}},
(* Cos[2 Pi n/3]: -1/2, -1/2, 1 -> mean 0; a/(2 Pi) = 1/3: converges with n^(-1/2). *)
{"dirichlet-07", "DirichletTest", Hold[Cos[2 Pi n/3]/Sqrt[n]], n, {}, True, True, {}},
(* a = 4 Pi/3: a/(2 Pi) = 2/3 not an integer; values -1/2, -1/2, 1, mean 0: converges. *)
{"dirichlet-08", "DirichletTest", Hold[Cos[4 Pi n/3]/n], n, {}, True, True, {}},
(* Sin[Pi n/3 + Pi/6] over a period: 1, 1/2, -1/2, -1, -1/2, 1/2 -> mean 0; n^(-1/3) -> 0: converges. *)
{"dirichlet-09", "DirichletTest", Hold[Sin[Pi n/3 + Pi/6]/n^(1/3)], n, {}, True, True, {}},
(* a = 2 Pi: Sin[2 Pi n] = 0 for every integer n, so the sum converges (to 0); but a/(2 Pi) = 1 is an integer: no oscillating factor, the test does not apply. *)
{"dirichlet-10", "DirichletTest", Hold[Sin[2 Pi n]/n], n, {}, True, False, {}},
(* a = 2 Pi: Cos[2 Pi n] = 1, the term is 1/n: diverges; precondition fails (and Dirichlet never proves divergence). *)
{"dirichlet-11", "DirichletTest", Hold[Cos[2 Pi n]/n], n, {}, False, False, {}},
(* a = 6 Pi: Cos = 1, the term is 1/Log[n]: diverges; no oscillation. *)
{"dirichlet-12", "DirichletTest", Hold[Cos[6 Pi n]/Log[n]], n, {}, False, False, {}},
(* a = 2 Pi, b = 1: the term is Sin[1]/n: diverges; no oscillation. *)
{"dirichlet-13", "DirichletTest", Hold[Sin[2 Pi n + 1]/n], n, {}, False, False, {}},
(* Sin[n] alone: does not tend to 0 (n mod Pi is dense): diverges; amplitude 1 never -> 0, conclusive nowhere. *)
{"dirichlet-14", "DirichletTest", Hold[Sin[n]], n, {}, False, False, {}},
(* Amplitude n/(n+1) -> 1: the term does not tend to 0: diverges; conclusive nowhere. *)
{"dirichlet-15", "DirichletTest", Hold[Cos[n] n/(n + 1)], n, {}, False, False, {}},
(* Amplitude Log[n]/n: derivative (1 - Log x)/x^2 < 0 for x > E, -> 0: converges. *)
{"dirichlet-16", "DirichletTest", Hold[Sin[n] Log[n]/n], n, {}, True, True, {}},
(* Amplitude n^2/(n^3 + 1) ~ 1/n, eventually decreasing: converges. *)
{"dirichlet-17", "DirichletTest", Hold[Sin[n] n^2/(n^3 + 1)], n, {}, True, True, {}},
(* Sin[a n]/n.  Real a off 2 Pi Z: Dirichlet, converges.  Real a in 2 Pi Z: terms are 0, converges.  Im[a] != 0: |Sin[a n]| ~ E^(|Im a| n)/2, diverges.  Truth Im[a] == 0; Dirichlet decides a real, a/(2 Pi) not an integer, Automatic (sinusoid branches) the rest. *)
{"dirichlet-18", "DirichletTest", Hold[Sin[a n]/n], n, {}, Im[a] == 0, True, {{a -> 1}, {a -> 2 Pi}, {a -> 0}, {a -> Pi}, {a -> I}, {a -> 1 + I}}},
(* Cos[a n]/n.  Real a off 2 Pi Z: converges.  a in 2 Pi Z: Cos = 1, harmonic series diverges.  a = Pi: (-1)^n/n converges.  Non-real a: exponential growth.  Truth: Im[a] == 0 && Sin[a/2] != 0. *)
{"dirichlet-19", "DirichletTest", Hold[Cos[a n]/n], n, {}, Im[a] == 0 && Sin[a/2] != 0, True, {{a -> 1}, {a -> Pi}, {a -> 0}, {a -> 2 Pi}, {a -> 4 Pi}, {a -> I}, {a -> 1 + I}}},
(* Sin[n] n^-p.  Re[p] > 0: |d/dx x^-p| = |p| x^(-Re p - 1) integrable (bounded variation), -> 0: converges.  Re[p] <= 0: |term| >= |Sin[n]| not -> 0: diverges (Automatic: unimodular base with amplitude).  Truth Re[p] > 0. *)
{"dirichlet-20", "DirichletTest", Hold[Sin[n]/n^p], n, {}, Re[p] > 0, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}, {p -> I}, {p -> 1/2 + I}}},
(* G = E^I, |G| = 1, G != 1; 1/n -> 0: converges. *)
{"dirichlet-21", "DirichletTest", Hold[E^(I n)/n], n, {}, True, True, {}},
(* x^n/n with x = E^(I theta): converges iff |x| <= 1 and x != 1, i.e. Im[theta] > 0, or theta real with theta/(2 Pi) not an integer.  Dirichlet decides the unimodular part, Automatic (x^n/n) the rest. *)
{"dirichlet-22", "DirichletTest", Hold[E^(I n theta)/n], n, {}, Im[theta] > 0 || (Im[theta] == 0 && Sin[theta/2] != 0), True, {{theta -> 1}, {theta -> Pi}, {theta -> 0}, {theta -> 2 Pi}, {theta -> I}, {theta -> -I}, {theta -> 1 + I}, {theta -> 1 - I}}},
(* G = E^(2 Pi I/5), a primitive 5th root of unity: partial sums periodic and bounded; n^(-1/2) -> 0: converges. *)
{"dirichlet-23", "DirichletTest", Hold[E^(2 Pi I n/5)/Sqrt[n]], n, {}, True, True, {}},
(* G = E^(2 Pi I) = 1: the term is 1/n: diverges; G = 1 is excluded, no oscillation. *)
{"dirichlet-24", "DirichletTest", Hold[E^(2 Pi I n)/n], n, {}, False, False, {}},
(* Leibniz: 1/Log[n] decreasing to 0 (defined from n = 2): converges. *)
{"dirichlet-25", "DirichletTest", Hold[(-1)^n/Log[n]], {n, 2, Infinity}, {}, True, True, {}},
(* (-1)^n with amplitude Log[n]/n, eventually decreasing to 0: converges. *)
{"dirichlet-26", "DirichletTest", Hold[(-1)^n Log[n]/n], n, {}, True, True, {}},
(* Amplitude Log[Log[n]]/Log[n]: derivative (1 - Log[Log x])/(x Log[x]^2) < 0 for x > E^E, -> 0: converges. *)
{"dirichlet-27", "DirichletTest", Hold[(-1)^n Log[Log[n]]/Log[n]], n, {}, True, True, {}},
(* Amplitude n/(n+1) -> 1: term does not tend to 0: diverges; conclusive nowhere. *)
{"dirichlet-28", "DirichletTest", Hold[(-1)^n n/(n + 1)], n, {}, False, False, {}},
(* (-1)^n n^-p: Re[p] > 0 converges (bounded variation as in dirichlet-20); Re[p] <= 0 |term| >= 1 diverges.  Truth Re[p] > 0. *)
{"dirichlet-29", "DirichletTest", Hold[(-1)^n/n^p], n, {}, Re[p] > 0, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}, {p -> I}, {p -> 1/2 + I}}},
(* (-1)^n Log[n]^q: |Log^q| = Log^Re[q].  Re[q] < 0: -> 0, and |derivative| = |q| Log^(Re q - 1)/x has Int dx/(x Log^(1 - Re q)) < oo: bounded variation, converges.  Re[q] >= 0: term does not -> 0, diverges.  Truth Re[q] < 0. *)
{"dirichlet-30", "DirichletTest", Hold[(-1)^n Log[n]^q], n, {}, Re[q] < 0, True, {{q -> -1}, {q -> -1/2}, {q -> 0}, {q -> 1}, {q -> I}, {q -> -1 + I}}},
(* Mod[n, 3] - 1 takes 0, 1, -1 (n = 1, 2, 3): zero mean, period 3; 1/n -> 0: converges. *)
{"dirichlet-31", "DirichletTest", Hold[(Mod[n, 3] - 1)/n], n, {}, True, True, {}},
(* Mod[n, 3] has mean 1 != 0: the sum dominates Sum 1/n restricted to two residue classes: diverges; nonzero mean, test does not apply. *)
{"dirichlet-32", "DirichletTest", Hold[Mod[n, 3]/n], n, {}, False, False, {}},
(* Mod[n, 2] - 1/2 = -(-1)^n/2: zero mean: converges. *)
{"dirichlet-33", "DirichletTest", Hold[(Mod[n, 2] - 1/2)/n], n, {}, True, True, {}},
(* Mod[n, 4] - 3/2 takes -1/2, 1/2, 3/2, -3/2: mean 0; n^(-1/2) -> 0: converges. *)
{"dirichlet-34", "DirichletTest", Hold[(Mod[n, 4] - 3/2)/Sqrt[n]], n, {}, True, True, {}},
(* Mod[n, 4] - 1 has mean 1/2: the sum ~ (1/2) Sum n^(-1/2) + convergent: diverges; nonzero mean. *)
{"dirichlet-35", "DirichletTest", Hold[(Mod[n, 4] - 1)/Sqrt[n]], n, {}, False, False, {}},
(* Sin[n]^2 = (1 - Cos[2 n])/2 has mean 1/2: Sum Sin[n]^2/n = Sum 1/(2n) - (convergent): diverges.  No zero-mean oscillating factor, and Dirichlet cannot prove divergence. *)
{"dirichlet-36", "DirichletTest", Hold[Sin[n]^2/n], n, {}, False, False, {}},
(* Amplitude 1/(n Log[n]) decreasing to 0: converges. *)
{"dirichlet-37", "DirichletTest", Hold[Sin[n]/(n Log[n])], n, {}, True, True, {}},
(* Amplitude n^(-1/10) -> 0 slowly but monotone: converges. *)
{"dirichlet-38", "DirichletTest", Hold[Cos[n]/n^(1/10)], n, {}, True, True, {}},
(* a = Sqrt[2], a/(2 Pi) irrational: bounded partial sums; 1/Log[n] -> 0: converges. *)
{"dirichlet-39", "DirichletTest", Hold[Sin[Sqrt[2] n]/Log[n]], n, {}, True, True, {}},
(* a = 1/1000: partial sums bounded by 1/|Sin[1/2000]| (large but finite): converges. *)
{"dirichlet-40", "DirichletTest", Hold[Cos[n/1000]/n], n, {}, True, True, {}},
(* Amplitude E^(-n) -> 0 monotone (also absolutely convergent): converges. *)
{"dirichlet-41", "DirichletTest", Hold[Sin[n] E^(-n)], n, {}, True, True, {}},
(* Amplitude E^(n/2)/n -> oo: term unbounded: diverges; amplitude never -> 0. *)
{"dirichlet-42", "DirichletTest", Hold[Sin[n] E^(n/2)/n], n, {}, False, False, {}},
(* Amplitude n^p/(n^2+1) ~ n^(p-2): -> 0 (bounded variation) iff Re[p] < 2: converges; Re[p] >= 2 the term does not -> 0: diverges.  Truth Re[p] < 2. *)
{"dirichlet-43", "DirichletTest", Hold[Sin[n] n^p/(n^2 + 1)], n, {}, Re[p] < 2, True, {{p -> 1}, {p -> 3/2}, {p -> 2}, {p -> 3}, {p -> 2 + I}}},
(* Cos[n] Log[n]^-q: |amplitude| = Log^(-Re q) -> 0 iff Re[q] > 0 (bounded variation as in dirichlet-30): converges; Re[q] <= 0 term does not -> 0.  Truth Re[q] > 0. *)
{"dirichlet-44", "DirichletTest", Hold[Cos[n]/Log[n]^q], n, {}, Re[q] > 0, True, {{q -> 1}, {q -> 1/2}, {q -> 0}, {q -> -1}, {q -> I}, {q -> 1 + I}}},
(* p real: amplitude n^-p/Log[n] -> 0 and eventually monotone iff p >= 0 (p = 0: Sin[n]/Log[n] converges); p < 0: term unbounded, diverges.  Truth p >= 0 (boundary included). *)
{"dirichlet-45", "DirichletTest", Hold[Sin[n]/(n^p Log[n])], n, {Assumptions -> Element[p, Reals]}, p >= 0, True, {{p -> 1}, {p -> 0}, {p -> -1/2}, {p -> -1}}},
(* x^n/n: Dirichlet on |x| = 1, x != 1; |x| < 1 absolutely convergent; |x| > 1 or x = 1 diverges.  Truth Abs[x] <= 1 && x != 1. *)
{"dirichlet-46", "DirichletTest", Hold[x^n/n], n, {}, Abs[x] <= 1 && x != 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 1/2}, {x -> 0}, {x -> 2}, {x -> -2}}},
(* Amplitude (1 + 1/n)^n -> E: term does not tend to 0: diverges; conclusive nowhere. *)
{"dirichlet-47", "DirichletTest", Hold[(-1)^n (1 + 1/n)^n], n, {}, False, False, {}},
(* Amplitude Sin[1/n] decreasing to 0: converges. *)
{"dirichlet-48", "DirichletTest", Hold[(-1)^n Sin[1/n]], n, {}, True, True, {}},
(* Amplitude Sqrt[n+1] - Sqrt[n] = 1/(Sqrt[n+1] + Sqrt[n]) decreasing to 0: converges. *)
{"dirichlet-49", "DirichletTest", Hold[(-1)^n (Sqrt[n + 1] - Sqrt[n])], n, {}, True, True, {}},
(* Sin[Pi n/2] = 1, 0, -1, 0: the series is Sum over odd n of +-n^-p alternating.  Re[p] > 0 converges; Re[p] <= 0 terms of modulus >= 1 at odd n: diverges.  Truth Re[p] > 0. *)
{"dirichlet-50", "DirichletTest", Hold[Sin[Pi n/2]/n^p], n, {}, Re[p] > 0, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}, {p -> I}}},
(* E^(I n) n^-p: as dirichlet-20.  Truth Re[p] > 0. *)
{"dirichlet-51", "DirichletTest", Hold[E^(I n)/n^p], n, {}, Re[p] > 0, True, {{p -> 1}, {p -> 1/3}, {p -> 0}, {p -> -2}, {p -> I}, {p -> 1 + I}}},
(* a real: Cos[a n]/Log[n] converges iff a/(2 Pi) is not an integer (else the term is 1/Log[n], divergent). *)
{"dirichlet-52", "DirichletTest", Hold[Cos[a n]/Log[n]], n, {Assumptions -> Element[a, Reals]}, Sin[a/2] != 0, True, {{a -> 1}, {a -> Pi}, {a -> 0}, {a -> 2 Pi}, {a -> -2 Pi}}},
(* (-1)^n x^n/n = (-x)^n/n: converges iff Abs[x] <= 1 && x != -1. *)
{"dirichlet-53", "DirichletTest", Hold[(-1)^n x^n/n], n, {}, Abs[x] <= 1 && x != -1, True, {{x -> -1}, {x -> 1}, {x -> I}, {x -> 1/2}, {x -> 2}, {x -> -2}}},
(* Alias: Sin[n]/n converges. *)
{"dirichlet-54", "DedekindTest", Hold[Sin[n]/n], n, {}, True, True, {}},
(* Alias: Leibniz series with n^(-1/2): converges. *)
{"dirichlet-55", "DedekindTest", Hold[(-1)^n/Sqrt[n]], n, {}, True, True, {}},
(* Alias, parametric: Cos[Pi n/3] has zero mean; amplitude n^-p -> 0 iff Re[p] > 0; else the term does not -> 0.  Truth Re[p] > 0. *)
{"dirichlet-56", "DedekindTest", Hold[Cos[Pi n/3]/n^p], n, {}, Re[p] > 0, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}, {p -> I}}},
(* Alias: Sin[n] alone diverges; conclusive nowhere. *)
{"dirichlet-57", "DedekindTest", Hold[Sin[n]], n, {}, False, False, {}},
(* Alias: x^n/Log[n] with x = E^(I theta): |x| < 1 converges; |x| = 1, x != 1 Dirichlet; x = 1 or |x| > 1 diverges. *)
{"dirichlet-58", "DedekindTest", Hold[E^(I n theta)/Log[n]], n, {}, Im[theta] > 0 || (Im[theta] == 0 && Sin[theta/2] != 0), True, {{theta -> 1}, {theta -> 0}, {theta -> 2 Pi}, {theta -> Pi}, {theta -> I}, {theta -> -I}}},
(* (-1)^n (-1)^n = 1 for integer n: the term is 1/n, divergent.  The "oscillation" has mean 1, and the amplitude (-1)^n/n is not smooth: no Dirichlet factorisation. *)
{"dirichlet-59", "DirichletTest", Hold[(-1)^n (-1)^n/n], n, {}, False, False, {}},
(* ============================== AbelTest ================================ *)
(* b = ArcTan[n] -> Pi/2 increasing; Sum (-1)^n/n converges: converges. *)
{"abel-01", "AbelTest", Hold[ArcTan[n] (-1)^n/n], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum Sin[n]/n converges (conditionally): converges. *)
{"abel-02", "AbelTest", Hold[ArcTan[n] Sin[n]/n], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum 1/n^2 converges: converges. *)
{"abel-03", "AbelTest", Hold[ArcTan[n]/n^2], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum 1/n diverges: Abel proves nothing; the term ~ Pi/(2n) diverges.  Conclusive nowhere. *)
{"abel-04", "AbelTest", Hold[ArcTan[n]/n], n, {}, False, False, {}},
(* b = (1 + 1/n)^n -> E increasing; Sum (-1)^n/n converges: converges. *)
{"abel-05", "AbelTest", Hold[(1 + 1/n)^n (-1)^n/n], n, {}, True, True, {}},
(* b = (1 + 1/n)^n; Sum 1/n^2: converges. *)
{"abel-06", "AbelTest", Hold[(1 + 1/n)^n/n^2], n, {}, True, True, {}},
(* Sum (-1)^n diverges: conclusive nowhere; the term tends to +-E, diverges. *)
{"abel-07", "AbelTest", Hold[(1 + 1/n)^n (-1)^n], n, {}, False, False, {}},
(* b = E^(1/n) -> 1 decreasing; Sum (-1)^n/Sqrt[n] converges: converges. *)
{"abel-08", "AbelTest", Hold[E^(1/n) (-1)^n/Sqrt[n]], n, {}, True, True, {}},
(* b = n/(n+1) -> 1 increasing; Sum (-1)^n/Log[n] converges: converges. *)
{"abel-09", "AbelTest", Hold[n/(n + 1) (-1)^n/Log[n]], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum x^n/n converges iff Abs[x] <= 1 && x != 1; elsewhere the term ~ (Pi/2) x^n/n diverges (Automatic).  Truth Abs[x] <= 1 && x != 1. *)
{"abel-10", "AbelTest", Hold[ArcTan[n] x^n/n], n, {}, Abs[x] <= 1 && x != 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 1/2}, {x -> 0}, {x -> 2}, {x -> -2}}},
(* b = ArcTan[n]; Sum n^-p converges iff Re[p] > 1; for Re[p] <= 1, ArcTan[n] = Pi/2 - 1/n + O(n^-3) so the term is (Pi/2) n^-p + absolutely convergent: diverges.  Truth Re[p] > 1. *)
{"abel-11", "AbelTest", Hold[ArcTan[n]/n^p], n, {}, Re[p] > 1, True, {{p -> 2}, {p -> 3/2}, {p -> 1}, {p -> 1/2}, {p -> 1 + I}, {p -> 2 + I}}},
(* b = E^(1/n) = 1 + O(1/n): same as abel-11.  Truth Re[p] > 1. *)
{"abel-12", "AbelTest", Hold[E^(1/n)/n^p], n, {}, Re[p] > 1, True, {{p -> 2}, {p -> 1}, {p -> 1/2}, {p -> 0}, {p -> 1 + I}}},
(* b = (1 + 1/n)^n; Sum (-1)^n n^-p converges iff Re[p] > 0; Re[p] <= 0 term does not -> 0.  Truth Re[p] > 0. *)
{"abel-13", "AbelTest", Hold[(1 + 1/n)^n (-1)^n/n^p], n, {}, Re[p] > 0, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}, {p -> I}}},
(* b = ArcTan[n]; Sum Sin[n] n^-p converges iff Re[p] > 0; else the term does not -> 0.  Truth Re[p] > 0. *)
{"abel-14", "AbelTest", Hold[ArcTan[n] Sin[n]/n^p], n, {}, Re[p] > 0, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}, {p -> 1/2 + I}}},
(* b = ArcTan[n]; Sum (-1)^n Log[n]^-q converges iff Re[q] > 0 (dirichlet-30); else the term does not -> 0.  Truth Re[q] > 0. *)
{"abel-15", "AbelTest", Hold[ArcTan[n] (-1)^n/Log[n]^q], n, {}, Re[q] > 0, True, {{q -> 1}, {q -> 1/2}, {q -> 0}, {q -> -1}, {q -> I}}},
(* Log[n] is unbounded (not an Abel factor) and 1/n -> 0 (not an Abel factor here).  Truth: Log[n]/n eventually decreasing to 0, Leibniz: converges.  No Abel factorisation. *)
{"abel-16", "AbelTest", Hold[Log[n] (-1)^n/n], n, {}, True, False, {}},
(* Log[n] unbounded, 1/n^2 -> 0: no Abel factor.  Truth: |term| <= Log[n]/n^2, absolutely convergent. *)
{"abel-17", "AbelTest", Hold[Log[n] Sin[n]/n^2], n, {}, True, False, {}},
(* ArcTan[1/n] -> 0 and 1/Log[n] -> 0: no factor with a nonzero limit.  Truth: amplitude ArcTan[1/n]/Log[n] decreasing to 0, Leibniz: converges. *)
{"abel-18", "AbelTest", Hold[ArcTan[1/n] (-1)^n/Log[n]], n, {}, True, False, {}},
(* 2 + Sin[n] is bounded but has no limit (not monotone): not an Abel factor.  Truth: 2 (-1)^n/n + (-1)^n Sin[n]/n, and (-1)^n Sin[n] = (Sin[(1+Pi) n] + Sin[(1-Pi) n])/2: both parts converge (Dirichlet): converges. *)
{"abel-19", "AbelTest", Hold[(2 + Sin[n]) (-1)^n/n], n, {}, True, False, {}},
(* After removing either Abel factor the cofactor ArcTan or n/(n+1) times (-1)^n still does not -> 0: Sum f/b diverges, conclusive nowhere.  The term tends to +-Pi/2: diverges. *)
{"abel-20", "AbelTest", Hold[ArcTan[n] n/(n + 1) (-1)^n], n, {}, False, False, {}},
(* b = Cos[1/n] -> 1 increasing; Sum (-1)^n/n: converges. *)
{"abel-21", "AbelTest", Hold[Cos[1/n] (-1)^n/n], n, {}, True, True, {}},
(* b = (1 - 1/n)^n -> 1/E increasing; Sum Sin[n]/Log[n] converges (Dirichlet): converges. *)
{"abel-22", "AbelTest", Hold[(1 - 1/n)^n Sin[n]/Log[n]], n, {}, True, True, {}},
(* b = n^(1/n) -> 1, decreasing for n >= 3; Sum (-1)^n/Log[n]: converges. *)
{"abel-23", "AbelTest", Hold[n^(1/n) (-1)^n/Log[n]], n, {}, True, True, {}},
(* b = Tanh[n] -> 1 increasing; Sum Sin[n]/n: converges. *)
{"abel-24", "AbelTest", Hold[Tanh[n] Sin[n]/n], n, {}, True, True, {}},
(* ArcCot[n] -> 0: not an Abel factor here, and Sum (-1)^n diverges anyway.  Truth: ArcCot[n] decreasing to 0, Leibniz: converges. *)
{"abel-25", "AbelTest", Hold[ArcCot[n] (-1)^n], n, {}, True, False, {}},
(* b = ArcTan[n]; Sum x^n/n^2 converges iff Abs[x] <= 1; |x| > 1 term grows.  Truth Abs[x] <= 1. *)
{"abel-26", "AbelTest", Hold[ArcTan[n] x^n/n^2], n, {}, Abs[x] <= 1, True, {{x -> 1}, {x -> -1}, {x -> I}, {x -> 1/2}, {x -> 2}, {x -> -3/2}}},
(* a real; b = (1 + 1/n)^n; Sum Cos[a n]/n converges iff a/(2 Pi) not an integer; for a in 2 Pi Z the term is (1 + 1/n)^n/n ~ E/n: diverges.  Truth Sin[a/2] != 0. *)
{"abel-27", "AbelTest", Hold[(1 + 1/n)^n Cos[a n]/n], n, {Assumptions -> Element[a, Reals]}, Sin[a/2] != 0, True, {{a -> 1}, {a -> Pi}, {a -> 0}, {a -> 2 Pi}, {a -> 4 Pi}}},
(* b = E^(1/n); Sum (-1)^n Log[n]^q converges iff Re[q] < 0; else term does not -> 0.  Truth Re[q] < 0. *)
{"abel-28", "AbelTest", Hold[E^(1/n) Log[n]^q (-1)^n], n, {}, Re[q] < 0, True, {{q -> -1}, {q -> -1/2}, {q -> 0}, {q -> 1}, {q -> I}}},
(* b = ArcTan[n]; Sum Sin[n x]/n converges iff Im[x] == 0; non-real x: exponential growth.  Truth Im[x] == 0. *)
{"abel-29", "AbelTest", Hold[ArcTan[n] Sin[n x]/n], n, {}, Im[x] == 0, True, {{x -> 1}, {x -> 0}, {x -> 2 Pi}, {x -> I}, {x -> 1 + I}}},
(* b = ArcTan[n]^2 -> Pi^2/4; Sum (-1)^n/n: converges. *)
{"abel-30", "AbelTest", Hold[ArcTan[n]^2 (-1)^n/n], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum ArcTan[2 n] (-1)^n/Sqrt[n] converges (amplitude ArcTan[2n]/Sqrt[n] -> 0, eventually decreasing): converges. *)
{"abel-31", "AbelTest", Hold[ArcTan[n] ArcTan[2 n] (-1)^n/Sqrt[n]], n, {}, True, True, {}},
(* b = 1 + 1/n -> 1 decreasing; Sum (-1)^n/Log[n]: converges. *)
{"abel-32", "AbelTest", Hold[(1 + 1/n) (-1)^n/Log[n]], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum (-1)^n Log[n]/n converges: converges. *)
{"abel-33", "AbelTest", Hold[ArcTan[n] (-1)^n Log[n]/n], n, {}, True, True, {}},
(* p real; b = ArcTan[n]; Sum (-1)^n n^-p converges iff p > 0; p <= 0 term does not -> 0.  Truth p > 0. *)
{"abel-34", "AbelTest", Hold[ArcTan[n] (-1)^n/n^p], n, {Assumptions -> Element[p, Reals]}, p > 0, True, {{p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}}},
(* b = ArcTan[n]; Sum E^(I n theta)/n converges iff |E^(I theta)| <= 1 and != 1; elsewhere the term ~ (Pi/2) x^n/n diverges. *)
{"abel-35", "AbelTest", Hold[ArcTan[n] E^(I n theta)/n], n, {}, Im[theta] > 0 || (Im[theta] == 0 && Sin[theta/2] != 0), True, {{theta -> 1}, {theta -> 0}, {theta -> 2 Pi}, {theta -> Pi}, {theta -> I}, {theta -> -I}}},
(* b = (1 + 1/n)^(n+1) -> E decreasing; Sum (-1)^n/Sqrt[n]: converges. *)
{"abel-36", "AbelTest", Hold[(1 + 1/n)^(n + 1) (-1)^n/Sqrt[n]], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum (Mod[n, 3] - 1)/n converges (zero-mean period 3): converges. *)
{"abel-37", "AbelTest", Hold[ArcTan[n] (Mod[n, 3] - 1)/n], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum Mod[n, 3]/n diverges (mean 1): conclusive nowhere; the term ~ (Pi/2) Mod[n,3]/n diverges. *)
{"abel-38", "AbelTest", Hold[ArcTan[n] Mod[n, 3]/n], n, {}, False, False, {}},
(* b = E^(1/n); Sum Sin[Sqrt[n]]/n converges (Euler-Maclaurin: Int Sin[Sqrt[x]]/x dx = 2 Int Sin[u]/u du): converges. *)
{"abel-39", "AbelTest", Hold[E^(1/n) Sin[Sqrt[n]]/n], n, {}, True, True, {}},
(* b = ArcTan[n]; Sum Sin[Sqrt[n]]/Sqrt[n] diverges (van der Corput e = 1/2, alpha = 1/2, beta = 0): conclusive nowhere.  The term is (Pi/2) Sin[Sqrt[n]]/Sqrt[n] - Sin[Sqrt[n]]/n^(3/2) + ...: divergent + absolutely convergent: diverges. *)
{"abel-40", "AbelTest", Hold[ArcTan[n] Sin[Sqrt[n]]/Sqrt[n]], n, {}, False, False, {}},
(* a real; b = ArcTan[n]; Sum Sin[n^(1/3)] n^-a converges iff a > 2/3 (van der Corput, exact for e = 1/3).  a <= 2/3: ArcTan[n] = Pi/2 - 1/n + ..., the correction is absolutely convergent for a > 0 and for a <= 0 the term does not -> 0: diverges.  Truth a > 2/3. *)
{"abel-41", "AbelTest", Hold[ArcTan[n] Sin[n^(1/3)]/n^a], n, {Assumptions -> Element[a, Reals]}, a > 2/3, True, {{a -> 1}, {a -> 2/3}, {a -> 1/2}, {a -> 0}, {a -> -1}}},
(* b = E^(-1/n) -> 1 increasing; Sum (-1)^n/n: converges. *)
{"abel-42", "AbelTest", Hold[E^(-1/n) (-1)^n/n], n, {}, True, True, {}},
(* b = E^(1/n^2) -> 1; Sum Sin[2 n]/Sqrt[n] converges (2/(2 Pi) not an integer): converges. *)
{"abel-43", "AbelTest", Hold[E^(1/n^2) Sin[2 n]/Sqrt[n]], n, {}, True, True, {}},
(* b = (n/(n+1))^n -> 1/E (decreasing); Sum (-1)^n/n: converges. *)
{"abel-44", "AbelTest", Hold[(n/(n + 1))^n (-1)^n/n], n, {}, True, True, {}},
(* b = E^(1/n); Sum 1/(n Log[n]^q) converges iff Re[q] > 1 (Re[q] = 1, Im[q] != 0: Int du/u^(1 + I t) oscillates, diverges); elsewhere the term ~ 1/(n Log^q) diverges.  Truth Re[q] > 1. *)
{"abel-45", "AbelTest", Hold[E^(1/n)/(n Log[n]^q)], n, {}, Re[q] > 1, True, {{q -> 2}, {q -> 3/2}, {q -> 1}, {q -> 0}, {q -> 1 + I}}},
(* b = Cos[1/n]^n = (1 - 1/(2 n^2) + ...)^n -> 1, eventually increasing; Sum (-1)^n/Log[n]: converges. *)
{"abel-46", "AbelTest", Hold[Cos[1/n]^n (-1)^n/Log[n]], n, {}, True, True, {}},
(* Sum Sin[n] diverges: conclusive nowhere; term does not -> 0: diverges. *)
{"abel-47", "AbelTest", Hold[ArcTan[n] Sin[n]], n, {}, False, False, {}},
(* E^(-n) -> 0 is not an Abel factor here (and Sum Sin[n] diverges).  Truth: |term| <= E^(-n): converges. *)
{"abel-48", "AbelTest", Hold[E^(-n) Sin[n]], n, {}, True, False, {}},
(* Sin[1/n] -> 0: not an Abel factor here.  Truth: Leibniz, converges. *)
{"abel-49", "AbelTest", Hold[Sin[1/n] (-1)^n], n, {}, True, False, {}},
(* E^Sqrt[Log[n]] is unbounded: not an Abel factor; 1/n -> 0 is not one either.  Truth: E^Sqrt[Log[x]]/x has derivative (1/(2 Sqrt[Log x]) - 1) E^Sqrt[Log x]/x^2 < 0 eventually and tends to 0 (E^Sqrt[Log n] = n^o(1)): Leibniz, converges. *)
{"abel-50", "AbelTest", Hold[E^Sqrt[Log[n]] (-1)^n/n], n, {}, True, False, {}},
(* 2 + (-1)^n is not smooth/monotone: no Abel factor.  Truth: 2 (-1)^n/n + 1/n: diverges. *)
{"abel-51", "AbelTest", Hold[(2 + (-1)^n) (-1)^n/n], n, {}, False, False, {}},
(* HarmonicNumber[n] is unbounded: no Abel factor.  Truth: |term| ~ Log[n]/n^2: absolutely convergent. *)
{"abel-52", "AbelTest", Hold[HarmonicNumber[n] (-1)^n/n^2], n, {}, True, False, {}},
(* b = E^(1/n); Sum x^n converges iff Abs[x] < 1; |x| >= 1 the term does not -> 0.  Truth Abs[x] < 1. *)
{"abel-53", "AbelTest", Hold[E^(1/n) x^n], n, {}, Abs[x] < 1, True, {{x -> 1/2}, {x -> 0}, {x -> 1}, {x -> -1}, {x -> I}, {x -> 2}}},
(* ========================= EulerMaclaurinTest =========================== *)
(* f' = Cos[Sqrt x]/(2 x^(3/2)) - Sin[Sqrt x]/x^2, integrable.  Int Sin[Sqrt x]/x dx = 2 Int Sin[u]/u du converges: converges. *)
{"em-01", "EulerMaclaurinTest", Hold[Sin[Sqrt[n]]/n], n, {}, True, True, {}},
(* As em-01 with Cos: Int Cos[Sqrt x]/x dx = 2 Int Cos[u]/u du converges: converges. *)
{"em-02", "EulerMaclaurinTest", Hold[Cos[Sqrt[n]]/n], n, {}, True, True, {}},
(* |f'| ~ |Cos[Sqrt x]|/(2x), Int |Cos[u]|/u du diverges: Integral |f'| = oo, not applicable.  Truth: van der Corput e = 1/2, alpha = 1/2 = 1 - e, beta = 0: diverges. *)
{"em-03", "EulerMaclaurinTest", Hold[Sin[Sqrt[n]]/Sqrt[n]], n, {}, False, False, {}},
(* |f'| << x^(-7/6), integrable.  Int Sin[x^(1/3)] x^(-1/2) dx = 3 Int u^(1/2) Sin[u] du diverges: diverges (decided by the iff). *)
{"em-04", "EulerMaclaurinTest", Hold[Sin[n^(1/3)]/Sqrt[n]], n, {}, False, True, {}},
(* |f'| <= 2/x^2.  Int Cos[Log x]/x dx = Sin[Log x] has no limit: diverges. *)
{"em-05", "EulerMaclaurinTest", Hold[Cos[Log[n]]/n], n, {}, False, True, {}},
(* Int Sin[Log x]/x dx = -Cos[Log x], no limit: diverges. *)
{"em-06", "EulerMaclaurinTest", Hold[Sin[Log[n]]/n], n, {}, False, True, {}},
(* |f'| ~ |Cos x|/x, Integral |f'| = oo: not applicable.  Truth: Dirichlet, converges. *)
{"em-07", "EulerMaclaurinTest", Hold[Sin[n]/n], n, {}, True, False, {}},
(* (-1)^n is not smooth in real n: not applicable.  Truth: Leibniz, converges. *)
{"em-08", "EulerMaclaurinTest", Hold[(-1)^n/n], n, {}, True, False, {}},
(* Sin[Pi x/2]/x: |f'| ~ (Pi/2) |Cos[Pi x/2]|/x, not integrable: not applicable.  Truth: alternating over odd n, converges. *)
{"em-09", "EulerMaclaurinTest", Hold[Sin[Pi n/2]/n], n, {}, True, False, {}},
(* f' = -2/x^3 integrable; Int 1/x^2 converges: converges. *)
{"em-10", "EulerMaclaurinTest", Hold[1/n^2], n, {}, True, True, {}},
(* f' = -1/x^2 integrable; Int 1/x diverges: diverges. *)
{"em-11", "EulerMaclaurinTest", Hold[1/n], n, {}, False, True, {}},
(* Int dx/(x Log x) = Log[Log x]: diverges. *)
{"em-12", "EulerMaclaurinTest", Hold[1/(n Log[n])], n, {}, False, True, {}},
(* Int dx/(x Log[x]^2) = -1/Log x: converges. *)
{"em-13", "EulerMaclaurinTest", Hold[1/(n Log[n]^2)], n, {}, True, True, {}},
(* n^-p: Integral |f'| = Int |p| x^(-Re p - 1) < oo for Re[p] > 0 (and p = 0); there Int x^-p converges iff Re[p] > 1 (Re[p] = 1, Im[p] != 0: x^(-I t)/(-I t) oscillates).  Re[p] <= 0, p != 0: the term does not -> 0 (Automatic).  Truth Re[p] > 1. *)
{"em-14", "EulerMaclaurinTest", Hold[1/n^p], n, {}, Re[p] > 1, True, {{p -> 2}, {p -> 3/2}, {p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}, {p -> 1 + I}, {p -> 2 + I}}},
(* Log[n]^q/n: |f'| ~ Log^Re[q]/x^2 integrable for every q.  Int Log[x]^q/x dx = Int u^q du converges iff Re[q] < -1 (Re[q] = -1: u^(I t)/(I t) oscillates).  Truth Re[q] < -1. *)
{"em-15", "EulerMaclaurinTest", Hold[Log[n]^q/n], n, {}, Re[q] < -1, True, {{q -> -2}, {q -> -3/2}, {q -> -1}, {q -> 0}, {q -> -1 + I}, {q -> -2 + I}}},
(* a real.  |f'| ~ |Cos[Sqrt x]|/(2 x^(a + 1/2)): Integral |f'| < oo iff a > 1/2; there Int Sin[Sqrt x] x^-a dx = 2 Int Sin[u] u^(1 - 2a) du converges.  a <= 1/2: van der Corput e = 1/2 (exact): diverges (Automatic).  Truth a > 1/2. *)
{"em-16", "EulerMaclaurinTest", Hold[Sin[Sqrt[n]]/n^a], n, {Assumptions -> Element[a, Reals]}, a > 1/2, True, {{a -> 1}, {a -> 3/4}, {a -> 1/2}, {a -> 1/4}, {a -> 0}, {a -> -1}}},
(* a real.  |f'| ~ x^(-a - 2/3): EM applies for a > 1/3; Int Sin[x^(1/3)] x^-a dx = 3 Int Sin[u] u^(2 - 3a) du converges iff a > 2/3.  a <= 1/3: van der Corput (exact): diverges.  Truth a > 2/3. *)
{"em-17", "EulerMaclaurinTest", Hold[Sin[n^(1/3)]/n^a], n, {Assumptions -> Element[a, Reals]}, a > 2/3, True, {{a -> 1}, {a -> 5/6}, {a -> 2/3}, {a -> 1/2}, {a -> 1/3}, {a -> 0}}},
(* a real.  |f'| ~ (3/4) x^(-1/4 - a): EM applies for a > 3/4, and there Int Cos[x^(3/4)] x^-a dx = (4/3) Int Cos[u] u^(1/3 - 4a/3) du converges.  a <= 3/4: van der Corput e = 3/4 (exact): converges iff a > 1/4.  Truth a > 1/4. *)
{"em-18", "EulerMaclaurinTest", Hold[Cos[n^(3/4)]/n^a], n, {Assumptions -> Element[a, Reals]}, a > 1/4, True, {{a -> 1}, {a -> 3/4}, {a -> 1/2}, {a -> 1/4}, {a -> 0}}},
(* |f'| ~ (3/2) x^(1/2) x^-2 = (3/2) x^(-3/2): integrable; Int Sin[x^(3/2)]/x^2 converges absolutely: converges. *)
{"em-19", "EulerMaclaurinTest", Hold[Sin[n^(3/2)]/n^2], n, {}, True, True, {}},
(* |f'| ~ (3/2) |Cos[x^(3/2)]| x^(-1/2): Integral |f'| = oo, not applicable.  Truth: second-derivative test, alpha = 1 > e/2 = 3/4: converges. *)
{"em-20", "EulerMaclaurinTest", Hold[Sin[n^(3/2)]/n], n, {}, True, False, {}},
(* |f'| ~ 2 x x^-3 = 2/x^2 integrable; Int Sin[x^2]/x^3 converges: converges. *)
{"em-21", "EulerMaclaurinTest", Hold[Sin[n^2]/n^3], n, {}, True, True, {}},
(* |f'| ~ 2 |Cos[x^2]|/x: not integrable, not applicable.  Truth: absolutely convergent. *)
{"em-22", "EulerMaclaurinTest", Hold[Sin[n^2]/n^2], n, {}, True, False, {}},
(* Sin[1/x]: f' = -Cos[1/x]/x^2 integrable; Int Sin[1/x] ~ Int 1/x diverges: diverges. *)
{"em-23", "EulerMaclaurinTest", Hold[Sin[1/n]], n, {}, False, True, {}},
(* 1 - Cos[1/x] ~ 1/(2 x^2): f' integrable, integral converges: converges. *)
{"em-24", "EulerMaclaurinTest", Hold[1 - Cos[1/n]], n, {}, True, True, {}},
(* E^(-Sqrt[x]): Int E^(-Sqrt x) dx = 2 Int u E^-u du converges: converges. *)
{"em-25", "EulerMaclaurinTest", Hold[E^(-Sqrt[n])], n, {}, True, True, {}},
(* |f'| ~ |Cos[Sqrt x]|/(2 x Log x): Int du/(u Log u)-type, not integrable: not applicable.  Truth: van der Corput e = 1/2, alpha = 1/2, beta = -1 < 0: converges. *)
{"em-26", "EulerMaclaurinTest", Hold[Sin[Sqrt[n]]/(Sqrt[n] Log[n])], n, {}, True, False, {}},
(* |f'| <= 3/x^3; Int Sin[Log x]/x^2 converges absolutely: converges. *)
{"em-27", "EulerMaclaurinTest", Hold[Sin[Log[n]]/n^2], n, {}, True, True, {}},
(* p > 0: |f'| <= (1 + p) x^(-p - 1) integrable.  Int Cos[Log x] x^-p dx = Int Cos[u] E^((1 - p) u) du converges iff p > 1 (p = 1: Int Cos[u] du diverges).  Truth p > 1. *)
{"em-28", "EulerMaclaurinTest", Hold[Cos[Log[n]]/n^p], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 2}, {p -> 3/2}, {p -> 1}, {p -> 1/2}}},
(* |f'| ~ x^(-3/2)/4 integrable.  Int Sin[x^(1/4)] x^(-3/4) dx = 4 Int Sin[u] du: diverges. *)
{"em-29", "EulerMaclaurinTest", Hold[Sin[n^(1/4)]/n^(3/4)], n, {}, False, True, {}},
(* |f'| ~ x^(-3/2)/Log x integrable.  Int Sin[x^(1/4)]/(x^(3/4) Log x) dx = Int Sin[u]/Log[u] du (u = x^(1/4)): Dirichlet integral, converges. *)
{"em-30", "EulerMaclaurinTest", Hold[Sin[n^(1/4)]/(n^(3/4) Log[n])], n, {}, True, True, {}},
(* |f'| ~ x^(-3/2) Log x integrable.  Int Sin[x^(1/4)] Log[x] x^(-3/4) dx = 16 Int Sin[u] Log[u] du: diverges. *)
{"em-31", "EulerMaclaurinTest", Hold[Sin[n^(1/4)] Log[n]/n^(3/4)], n, {}, False, True, {}},
(* |f'| ~ 1/(2 x^(3/2)) integrable.  Int E^(I Sqrt x)/x dx = 2 Int E^(I u)/u du converges: converges. *)
{"em-32", "EulerMaclaurinTest", Hold[E^(I Sqrt[n])/n], n, {}, True, True, {}},
(* |f'| ~ 1/(2x): not integrable, not applicable.  Truth: van der Corput, alpha = 1 - e, beta = 0: diverges. *)
{"em-33", "EulerMaclaurinTest", Hold[E^(I Sqrt[n])/Sqrt[n]], n, {}, False, False, {}},
(* Mod is not smooth: not applicable.  Truth: 0 <= term <= 1/n^2: converges. *)
{"em-34", "EulerMaclaurinTest", Hold[Mod[n, 2]/n^2], n, {}, True, False, {}},
(* Prime is not a smooth function of real n: not applicable.  Truth: Euler, Sum 1/p diverges. *)
{"em-35", "EulerMaclaurinTest", Hold[1/Prime[n]], n, {}, False, False, {}},
(* Not applicable (Prime).  Truth: 1/p_n^2 <= 1/n^2: converges. *)
{"em-36", "EulerMaclaurinTest", Hold[1/Prime[n]^2], n, {}, True, False, {}},
(* Abs is not smooth: not applicable.  Truth: |term| <= 1/n^2: converges. *)
{"em-37", "EulerMaclaurinTest", Hold[Abs[Sin[n]]/n^2], n, {}, True, False, {}},
(* 1/(n Log[n]^q): |f'| ~ Log^(-Re q)/x^2 integrable for every q.  Int du/u^q converges iff Re[q] > 1 (Re[q] = 1, Im[q] != 0: oscillating primitive, diverges).  Truth Re[q] > 1. *)
{"em-38", "EulerMaclaurinTest", Hold[1/(n Log[n]^q)], n, {}, Re[q] > 1, True, {{q -> 2}, {q -> 3/2}, {q -> 1}, {q -> 0}, {q -> 1 + I}}},
(* |f'| ~ Log x/x^(3/2) integrable.  Int Sin[Sqrt x] Log[x]/x dx = 4 Int Sin[u] Log[u]/u du: Dirichlet integral (Log[u]/u decreasing to 0), converges. *)
{"em-39", "EulerMaclaurinTest", Hold[Sin[Sqrt[n]] Log[n]/n], n, {}, True, True, {}},
(* Cos[Sqrt x]^2/x = (1 + Cos[2 Sqrt x])/(2x): f' = -Sin[2 Sqrt x]/(2 x^(3/2)) - Cos[Sqrt x]^2/x^2, integrable.  Int diverges (the 1/(2x) part): diverges. *)
{"em-40", "EulerMaclaurinTest", Hold[Cos[Sqrt[n]]^2/n], n, {}, False, True, {}},
(* |f'| <= 1/x^2 + 2/x^3, integrable: Sin[n] is allowed here.  Int Sin[x]/x^2 converges at oo: converges. *)
{"em-41", "EulerMaclaurinTest", Hold[Sin[n]/n^2], n, {}, True, True, {}},
(* |f'| <= x^(-3/2) + (3/2) x^(-5/2) integrable; Int Cos[x]/x^(3/2) converges: converges. *)
{"em-42", "EulerMaclaurinTest", Hold[Cos[n]/n^(3/2)], n, {}, True, True, {}},
(* Sin[n] n^-p: Integral |f'| < oo iff Re[p] > 1 (there it converges); 0 < Re[p] <= 1 Dirichlet, converges; Re[p] <= 0 term does not -> 0.  Automatic decides the remainder (unimodular base).  Truth Re[p] > 0. *)
{"em-43", "EulerMaclaurinTest", Hold[Sin[n]/n^p], n, {}, Re[p] > 0, True, {{p -> 2}, {p -> 3/2}, {p -> 1}, {p -> 1/2}, {p -> 0}, {p -> -1}}},
(* |f'| <= 1/x^2 + 2/x^3: Int E^(I x)/x^2 converges: converges. *)
{"em-44", "EulerMaclaurinTest", Hold[E^(I n)/n^2], n, {}, True, True, {}},
(* b real.  |f'| ~ |Cos[Sqrt x]| Log[x]^b/(2x): Integral |f'| < oo iff b < -1, and there Int = 2^(b+1) Int Sin[u] Log[u]^b du converges.  b >= -1: van der Corput e = 1/2, alpha = 1/2 = 1 - e (exact): converges iff beta = b < 0.  Truth b < 0. *)
{"em-45", "EulerMaclaurinTest", Hold[Sin[Sqrt[n]] Log[n]^b/Sqrt[n]], n, {Assumptions -> Element[b, Reals]}, b < 0, True, {{b -> -2}, {b -> -1}, {b -> -1/2}, {b -> 0}, {b -> 1}}},
(* Rational ~ 1/n^2: converges. *)
{"em-46", "EulerMaclaurinTest", Hold[n^2/(n^4 + 1)], n, {}, True, True, {}},
(* Rational ~ 1/n: diverges. *)
{"em-47", "EulerMaclaurinTest", Hold[(n + 1)/(n^2 + 3)], n, {}, False, True, {}},
(* x^5 E^(-x^(1/3)): Int = 3 Int u^17 E^-u du converges: converges. *)
{"em-48", "EulerMaclaurinTest", Hold[n^5 E^(-n^(1/3))], n, {}, True, True, {}},
(* Int Log[x]/x^(3/2) converges: converges. *)
{"em-49", "EulerMaclaurinTest", Hold[Log[n]/n^(3/2)], n, {}, True, True, {}},
(* Int dx/(x Log x Log[Log x]) = Log[Log[Log x]]: diverges. *)
{"em-50", "EulerMaclaurinTest", Hold[1/(n Log[n] Log[Log[n]])], n, {}, False, True, {}},
(* p > 0: Sin[x^-p] ~ x^-p; f' integrable; integral converges iff p > 1.  Truth p > 1. *)
{"em-51", "EulerMaclaurinTest", Hold[Sin[1/n^p]], n, {Assumptions -> p > 0}, p > 1, True, {{p -> 2}, {p -> 3/2}, {p -> 1}, {p -> 1/2}}},
(* a > 0: Log[1 + x^-a] ~ x^-a; integral converges iff a > 1.  Truth a > 1. *)
{"em-52", "EulerMaclaurinTest", Hold[Log[1 + 1/n^a]], n, {Assumptions -> a > 0}, a > 1, True, {{a -> 2}, {a -> 3/2}, {a -> 1}, {a -> 1/2}}},
(* x Sin[1/x] -> 1; f' = Sin[1/x] - Cos[1/x]/x = O(x^-3) integrable; Int diverges: diverges. *)
{"em-53", "EulerMaclaurinTest", Hold[n Sin[1/n]], n, {}, False, True, {}},
(* |f'| << 1/(x^2 Log x).  Int Sin[Log x]/(x Log x) dx = Int Sin[u]/u du converges: converges. *)
{"em-54", "EulerMaclaurinTest", Hold[Sin[Log[n]]/(n Log[n])], n, {}, True, True, {}},
(* n^(-1 + I): |f'| ~ |I - 1| x^-2 integrable; Int x^(-1 + I) dx = x^I/I oscillates: diverges. *)
{"em-55", "EulerMaclaurinTest", Hold[n^(-1 + I)], n, {}, False, True, {}},
(* |f'| ~ (2/3) x^(-4/3) integrable.  Int Cos[x^(2/3)]/x dx = (3/2) Int Cos[u]/u du converges: converges. *)
{"em-56", "EulerMaclaurinTest", Hold[Cos[n^(2/3)]/n], n, {}, True, True, {}},
(* |f'| ~ (2/3) x^(-2/3): not integrable, not applicable.  Truth: van der Corput e = 2/3, alpha = 1/3 = 1 - e, beta = 0: diverges. *)
{"em-57", "EulerMaclaurinTest", Hold[Cos[n^(2/3)]/n^(1/3)], n, {}, False, False, {}},
(* |f'| ~ (3/2) x^(-1): not integrable, not applicable.  Truth: |term| = n^(-3/2): absolutely convergent. *)
{"em-58", "EulerMaclaurinTest", Hold[E^(I n^(3/2))/n^(3/2)], n, {}, True, False, {}},
(* Floor is not smooth: not applicable.  Truth: Floor[n^(3/2)] >= n^(3/2) - 1, term <= 2 n^(-3/2): converges. *)
{"em-59", "EulerMaclaurinTest", Hold[1/Floor[n^(3/2)]], n, {}, True, False, {}},
(* Abs: not applicable.  Truth: |Sin n| >= Sin[n]^2 and Sum Sin[n]^2/n diverges: diverges. *)
{"em-60", "EulerMaclaurinTest", Hold[Abs[Sin[n]]/n], n, {}, False, False, {}},
(* |f'| ~ x^(-5/4)/2 integrable.  Int Sin[Sqrt x] x^(-3/4) dx = 2 Int Sin[u] u^(-1/2) du converges: converges. *)
{"em-61", "EulerMaclaurinTest", Hold[Sin[Sqrt[n]]/n^(3/4)], n, {}, True, True, {}},
(* |f'| ~ x^(-8/5)/5 integrable.  Int Cos[x^(1/5)] x^(-4/5) dx = 5 Int Cos[u] du: diverges. *)
{"em-62", "EulerMaclaurinTest", Hold[Cos[n^(1/5)]/n^(4/5)], n, {}, False, True, {}},
(* |f'| ~ x^(-17/10)/5 integrable.  Int Cos[x^(1/5)] x^(-9/10) dx = 5 Int Cos[u] u^(-1/2) du converges: converges. *)
{"em-63", "EulerMaclaurinTest", Hold[Cos[n^(1/5)]/n^(9/10)], n, {}, True, True, {}},
(* |f'| ~ (3/2) x^(-2) integrable; Int converges absolutely: converges. *)
{"em-64", "EulerMaclaurinTest", Hold[E^(I n^(3/2))/n^(5/2)], n, {}, True, True, {}},
(* x^p E^-x: smooth, Integral |f'| < oo and Int x^p E^-x converges for every p: converges. *)
{"em-65", "EulerMaclaurinTest", Hold[n^p E^(-n)], n, {}, True, True, {{p -> -1}, {p -> 0}, {p -> 5}, {p -> I}}},
(* =========================== VanDerCorputTest =========================== *)
(* e = 1/2, alpha = 1/2 = 1 - e, beta = 0: diverges (exact tier). *)
{"vdc-01", "VanDerCorputTest", Hold[Sin[Sqrt[n]]/Sqrt[n]], n, {}, False, True, {}},
(* e = 1/2, alpha = 1 - e, beta = -1 < 0: converges. *)
{"vdc-02", "VanDerCorputTest", Hold[Sin[Sqrt[n]]/(Sqrt[n] Log[n])], n, {}, True, True, {}},
(* e = 1/2, alpha = 1 - e, beta = 1: diverges. *)
{"vdc-03", "VanDerCorputTest", Hold[Sin[Sqrt[n]] Log[n]/Sqrt[n]], n, {}, False, True, {}},
(* e = 1/3, alpha = 2/3 = 1 - e, beta = 0: diverges. *)
{"vdc-04", "VanDerCorputTest", Hold[Cos[n^(1/3)]/n^(2/3)], n, {}, False, True, {}},
(* e = 1/3, alpha = 1 - e, beta = -1/2 < 0: converges. *)
{"vdc-05", "VanDerCorputTest", Hold[Cos[n^(1/3)]/(n^(2/3) Sqrt[Log[n]])], n, {}, True, True, {}},
(* e = 1/3, alpha = 3/4 > 2/3: converges. *)
{"vdc-06", "VanDerCorputTest", Hold[E^(I n^(1/3))/n^(3/4)], n, {}, True, True, {}},
(* e = 1/3, alpha = 1/2 < 2/3: diverges. *)
{"vdc-07", "VanDerCorputTest", Hold[E^(I n^(1/3))/Sqrt[n]], n, {}, False, True, {}},
(* a real, e = 1/3: converges iff a > 2/3 (beta = 0, the boundary diverges). *)
{"vdc-08", "VanDerCorputTest", Hold[Sin[n^(1/3)]/n^a], n, {Assumptions -> Element[a, Reals]}, a > 2/3, True, {{a -> 1}, {a -> 2/3}, {a -> 1/2}, {a -> 0}, {a -> -1}}},
(* a real, e = 1/4, beta = -1: converges iff a > 3/4 or a = 3/4: a >= 3/4. *)
{"vdc-09", "VanDerCorputTest", Hold[Sin[n^(1/4)]/(n^a Log[n])], n, {Assumptions -> Element[a, Reals]}, a >= 3/4, True, {{a -> 1}, {a -> 3/4}, {a -> 1/2}, {a -> 0}, {a -> -1}}},
(* a real, e = 1/4, beta = 1: converges iff a > 3/4. *)
{"vdc-10", "VanDerCorputTest", Hold[Sin[n^(1/4)] Log[n]/n^a], n, {Assumptions -> Element[a, Reals]}, a > 3/4, True, {{a -> 1}, {a -> 3/4}, {a -> 1/2}, {a -> 0}}},
(* c = 2, d = 1, e = 1/2, alpha = 1/2 = 1 - e, beta = 0: diverges. *)
{"vdc-11", "VanDerCorputTest", Hold[Sin[2 Sqrt[n] + 1]/Sqrt[n]], n, {}, False, True, {}},
(* c = 1/3, e = 1/2, alpha = 1/2, beta = -2: converges. *)
{"vdc-12", "VanDerCorputTest", Hold[Sin[Sqrt[n]/3]/(Sqrt[n] Log[n]^2)], n, {}, True, True, {}},
(* c = -5 (Cos is even), e = 2/3, alpha = 1/3 = 1 - e, beta = 0: diverges. *)
{"vdc-13", "VanDerCorputTest", Hold[Cos[-5 n^(2/3)]/n^(1/3)], n, {}, False, True, {}},
(* e = 2/3, alpha = 1/3, beta = -1: converges. *)
{"vdc-14", "VanDerCorputTest", Hold[Cos[n^(2/3)]/(n^(1/3) Log[n])], n, {}, True, True, {}},
(* e = 9/10, alpha = 1/10 = 1 - e, beta = 0: diverges. *)
{"vdc-15", "VanDerCorputTest", Hold[E^(I n^(9/10))/n^(1/10)], n, {}, False, True, {}},
(* e = 9/10, alpha = 1/5 > 1/10: converges. *)
{"vdc-16", "VanDerCorputTest", Hold[E^(I n^(9/10))/n^(1/5)], n, {}, True, True, {}},
(* c = -Pi, e = 1/2, alpha = 3/5 > 1/2: converges. *)
{"vdc-17", "VanDerCorputTest", Hold[E^(-I Pi Sqrt[n])/n^(3/5)], n, {}, True, True, {}},
(* alpha = 0: Sin[Sqrt[n]] does not tend to 0 (Sqrt[n] increases with steps -> 0, so it passes near Pi/2 + Pi k): diverges. *)
{"vdc-18", "VanDerCorputTest", Hold[Sin[Sqrt[n]]], n, {}, False, True, {}},
(* b real, e = 1/2, alpha = 1/2 = 1 - e: converges iff beta = b < 0. *)
{"vdc-19", "VanDerCorputTest", Hold[Sin[Sqrt[n]] Log[n]^b/Sqrt[n]], n, {Assumptions -> Element[b, Reals]}, b < 0, True, {{b -> -1}, {b -> -1/2}, {b -> 0}, {b -> 1}}},
(* b real, e = 1/3, alpha = 2/3 = 1 - e: converges iff b < 0. *)
{"vdc-20", "VanDerCorputTest", Hold[E^(I n^(1/3)) Log[n]^b/n^(2/3)], n, {Assumptions -> Element[b, Reals]}, b < 0, True, {{b -> -2}, {b -> -1/2}, {b -> 0}, {b -> 1/2}}},
(* e = 3/2: second-derivative test, alpha = 1 > e/2 = 3/4: converges (not absolutely). *)
{"vdc-21", "VanDerCorputTest", Hold[Sin[n^(3/2)]/n], n, {}, True, True, {}},
(* e = 3/2, alpha = 4/5 > 3/4: converges. *)
{"vdc-22", "VanDerCorputTest", Hold[Sin[n^(3/2)]/n^(4/5)], n, {}, True, True, {}},
(* e = 3/2, alpha = 3/4 = e/2: outside the second-derivative region (gap: unevaluated).  Truth: exponent pair (2/7, 4/7) gives block sums << (N^(1/2))^(2/7) N^(4/7) = N^(5/7); times N^(-3/4) the dyadic blocks are N^(-1/28), summable: converges. *)
{"vdc-23", "VanDerCorputTest", Hold[Sin[n^(3/2)]/n^(3/4)], n, {}, True, False, {}},
(* e = 3/2, alpha = 37/50 < 3/4: gap.  Truth: blocks N^(5/7 - 37/50) = N^(-9/350), summable: converges. *)
{"vdc-24", "VanDerCorputTest", Hold[Sin[n^(3/2)]/n^(37/50)], n, {}, True, False, {}},
(* e = 3/2, alpha = 3/4, beta = 1: gap.  Truth: blocks N^(-1/28) Log N, summable: converges. *)
{"vdc-25", "VanDerCorputTest", Hold[Sin[n^(3/2)] Log[n]/n^(3/4)], n, {}, True, False, {}},
(* e = 3/2, alpha = 1/2: convergence would need block sums o(N^(1/2)) summably (beyond the exponent-pair conjecture); the stationary-window argument gives only windows of size N^(1/4 - 1/2) -> 0.  Open. *)
{"vdc-26", "VanDerCorputTest", Hold[Sin[n^(3/2)]/Sqrt[n]], n, {}, Open, False, {}},
(* As vdc-26 with E^(I .): Open. *)
{"vdc-27", "VanDerCorputTest", Hold[E^(I n^(3/2))/Sqrt[n]], n, {}, Open, False, {}},
(* alpha = 0: Sin[n^(3/2)] does not tend to 0 (the increments (3/2) Sqrt[n] + ... change by ~ n^(-1/2) -> 0 and sweep every residue mod Pi): diverges. *)
{"vdc-28", "VanDerCorputTest", Hold[Sin[n^(3/2)]], n, {}, False, True, {}},
(* alpha = -1/4 < 0: term unbounded along a subsequence: diverges. *)
{"vdc-29", "VanDerCorputTest", Hold[Sin[n^(3/2)] n^(1/4)], n, {}, False, True, {}},
(* e = 3/2, alpha = 0, beta = -1 (the term -> 0).  Stationary windows: f'' = 3/(8 Pi Sqrt[x]), windows of length ~ x_m^(1/4) give sums >> x_m^(1/4)/Log[x_m] -> oo: diverges.  In the tier alpha <= 0. *)
{"vdc-30", "VanDerCorputTest", Hold[E^(I n^(3/2))/Log[n]], n, {}, False, True, {}},
(* e = 3/2, alpha = 1/5: gap (0 < alpha <= 3/4).  Stationary windows: x_m^(1/4 - 1/5) -> oo: diverges. *)
{"vdc-31", "VanDerCorputTest", Hold[E^(I n^(3/2))/n^(1/5)], n, {}, False, False, {}},
(* e = 3/2, alpha = 1/4 = 1 - e/2: gap.  Stationary windows of modulus >> 1 (not -> 0): diverges. *)
{"vdc-32", "VanDerCorputTest", Hold[E^(I n^(3/2))/n^(1/4)], n, {}, False, False, {}},
(* e = 5/4, alpha = 2/3 > e/2 = 5/8: converges. *)
{"vdc-33", "VanDerCorputTest", Hold[E^(I n^(5/4))/n^(2/3)], n, {}, True, True, {}},
(* e = 7/4, alpha = 9/10 > 7/8: converges. *)
{"vdc-34", "VanDerCorputTest", Hold[E^(I n^(7/4))/n^(9/10)], n, {}, True, True, {}},
(* e = 7/4, alpha = 7/8 = e/2: gap.  Truth: pair (2/7, 4/7): blocks << N^((3/4)(2/7) + 4/7) = N^(11/14), times N^(-7/8): N^(-5/56), summable: converges. *)
{"vdc-35", "VanDerCorputTest", Hold[Cos[n^(7/4)]/n^(7/8)], n, {}, True, False, {}},
(* e = 3/2, a real: a > 3/4 converges, a <= 0 diverges, 0 < a <= 3/4 is not decided (contains the open a = 1/2): whole answer unevaluated.  The full truth is not known. *)
{"vdc-36", "VanDerCorputTest", Hold[Sin[n^(3/2)]/n^a], n, {Assumptions -> Element[a, Reals]}, Open, False, {}},
(* Under a > 3/4 every value is in the second-derivative region: converges. *)
{"vdc-37", "VanDerCorputTest", Hold[Sin[n^(3/2)]/n^a], n, {Assumptions -> a > 3/4}, True, True, {}},
(* Under a <= 0: the term does not tend to 0: diverges. *)
{"vdc-38", "VanDerCorputTest", Hold[Sin[n^(3/2)]/n^a], n, {Assumptions -> a <= 0}, False, True, {}},
(* e = 5/2: third-derivative test, alpha = 23/24 > (e + 3)/6 = 11/12: converges (not absolutely). *)
{"vdc-39", "VanDerCorputTest", Hold[Sin[n^(5/2)]/n^(23/24)], n, {}, True, True, {}},
(* e = 5/2, alpha = 11/12 = (e + 3)/6: gap.  Truth: pair (1/14, 11/14): blocks << N^((3/2)(1/14) + 11/14) = N^(25/28), times N^(-11/12): N^(-1/42), summable: converges. *)
{"vdc-40", "VanDerCorputTest", Hold[Sin[n^(5/2)]/n^(11/12)], n, {}, True, False, {}},
(* e = 9/4, alpha = 19/20 > (e + 3)/6 = 7/8: converges. *)
{"vdc-41", "VanDerCorputTest", Hold[E^(I n^(9/4))/n^(19/20)], n, {}, True, True, {}},
(* alpha = 0, |term| = 1: diverges. *)
{"vdc-42", "VanDerCorputTest", Hold[E^(I n^(9/4))], n, {}, False, True, {}},
(* e = 5/2, alpha = 1/2: far below every known bound; Open. *)
{"vdc-43", "VanDerCorputTest", Hold[Sin[n^(5/2)]/Sqrt[n]], n, {}, Open, False, {}},
(* e = 5/2, alpha = 2 > 11/12 (absolutely convergent too): converges. *)
{"vdc-44", "VanDerCorputTest", Hold[Sin[n^(5/2)]/n^2], n, {}, True, True, {}},
(* e = 11/4, alpha = 1 > (e + 3)/6 = 23/24: converges (not absolutely). *)
{"vdc-45", "VanDerCorputTest", Hold[Cos[n^(11/4)]/n], n, {}, True, True, {}},
(* n Log[n] phase, alpha = 3/4 > 1/2: converges. *)
{"vdc-46", "VanDerCorputTest", Hold[E^(I n Log[n])/n^(3/4)], n, {}, True, True, {}},
(* n Log[n] phase, alpha = 1 > 1/2: converges. *)
{"vdc-47", "VanDerCorputTest", Hold[Sin[n Log[n]]/n], n, {}, True, True, {}},
(* c = 2, n Log[n] phase, alpha = 2/3 > 1/2: converges. *)
{"vdc-48", "VanDerCorputTest", Hold[Cos[2 n Log[n]]/n^(2/3)], n, {}, True, True, {}},
(* n Log[n] phase, alpha = 0, |term| = 1: diverges. *)
{"vdc-49", "VanDerCorputTest", Hold[E^(I n Log[n])], n, {}, False, True, {}},
(* n Log[n] phase, alpha = 1/2: gap.  Stationary windows: f'' = 1/(2 Pi x), windows of length ~ Sqrt[x_m] give sums >> Sqrt[x_m] x_m^(-1/2) = const, not -> 0: diverges. *)
{"vdc-50", "VanDerCorputTest", Hold[E^(I n Log[n])/Sqrt[n]], n, {}, False, False, {}},
(* n Log[n] phase, alpha = 1/3: gap; windows >> x_m^(1/6) -> oo: diverges. *)
{"vdc-51", "VanDerCorputTest", Hold[E^(I n Log[n])/n^(1/3)], n, {}, False, False, {}},
(* Integer e = 2 (polynomial phase): not treated.  Truth: absolutely convergent. *)
{"vdc-52", "VanDerCorputTest", Hold[Sin[n^2]/n^2], n, {}, True, False, {}},
(* Integer e = 3: not treated.  Truth: |term| = n^(-3/2), absolutely convergent. *)
{"vdc-53", "VanDerCorputTest", Hold[E^(I n^3)/n^(3/2)], n, {}, True, False, {}},
(* Integer e = 2: not treated.  Truth: n^2/(2 Pi) is equidistributed mod 1 (Weyl), so Sin[n^2] does not tend to 0: diverges. *)
{"vdc-54", "VanDerCorputTest", Hold[Sin[n^2]], n, {}, False, False, {}},
(* Integer e = 1 (linear phase, Dirichlet's domain): not treated.  Truth: converges. *)
{"vdc-55", "VanDerCorputTest", Hold[Sin[2 n]/n], n, {}, True, False, {}},
(* Complex c: E^((-1 + I) Sqrt[n]) has modulus E^(-Sqrt[n]); not a real phase, not applicable.  Truth: absolutely convergent. *)
{"vdc-56", "VanDerCorputTest", Hold[E^((-1 + I) Sqrt[n])/Sqrt[n]], n, {}, True, False, {}},
(* Complex c: modulus E^(Sqrt[n])/n^3 -> oo: diverges; not applicable. *)
{"vdc-57", "VanDerCorputTest", Hold[E^((1 + I) Sqrt[n])/n^3], n, {}, False, False, {}},
(* Complex c: |Sin[(1 + I) Sqrt[n]]| ~ E^(Sqrt[n])/2: diverges; not applicable. *)
{"vdc-58", "VanDerCorputTest", Hold[Sin[(1 + I) Sqrt[n]]/n], n, {}, False, False, {}},
(* Phase Sqrt[n] + Log[n] (a non-constant lower-order term): not of the form c n^e + d.  Truth: phi' = 1/(2 Sqrt x) + 1/x decreases to 0, so van der Corput's lemma still equates sum and integral; Int Sin[Sqrt x + Log x]/x dx = 2 Int Sin[u + 2 Log u]/u du converges (phase derivative -> 1, amplitude 1/(u + 2) after dividing by it, decreasing): converges. *)
{"vdc-59", "VanDerCorputTest", Hold[Sin[Sqrt[n] + Log[n]]/n], n, {}, True, False, {}},
(* Phase n^(3/2) + n: not of the form c n^e + d.  Truth: f'' is that of n^(3/2), the second-derivative test gives blocks N^(3/4), alpha = 1 > 3/4: converges. *)
{"vdc-60", "VanDerCorputTest", Hold[Sin[n^(3/2) + n]/n], n, {}, True, False, {}},
(* Constant d = 3 is allowed: e = 1/2, alpha = 1 > 1/2: converges. *)
{"vdc-61", "VanDerCorputTest", Hold[Sin[Sqrt[n] + 3]/n], n, {}, True, True, {}},
(* c = Pi, d = -Pi/4, e = 1/2, alpha = 1/2 = 1 - e, beta = 0: diverges. *)
{"vdc-62", "VanDerCorputTest", Hold[Cos[Pi Sqrt[n] - Pi/4]/Sqrt[n]], n, {}, False, True, {}},
(* Amplitude 1/(Sqrt[n] + 1) ~ n^(-1/2), monotone: e = 1/2, alpha = 1/2, beta = 0: diverges (Int 2 u Sin[u]/(u + 1) du diverges). *)
{"vdc-63", "VanDerCorputTest", Hold[Sin[Sqrt[n]]/(Sqrt[n] + 1)], n, {}, False, True, {}},
(* Constant C = 3, e = 1/2, alpha = 2/3 > 1/2: converges. *)
{"vdc-64", "VanDerCorputTest", Hold[3 Sin[Sqrt[n]]/n^(2/3)], n, {}, True, True, {}},
(* c = -1, e = 1/2, alpha = 1/2, beta = 1: diverges. *)
{"vdc-65", "VanDerCorputTest", Hold[E^(-I Sqrt[n]) Log[n]/Sqrt[n]], n, {}, False, True, {}},
(* n Log[n] phase, alpha = 0: Sin[n Log[n]] does not tend to 0 (the increments Log[n] + 1 + O(1/n) would have to stay near Pi Z, but they increase continuously with steps -> 0): diverges. *)
{"vdc-66", "VanDerCorputTest", Hold[Sin[n Log[n]]], n, {}, False, True, {}}
}
