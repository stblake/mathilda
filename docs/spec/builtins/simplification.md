# Simplification

Functions for transforming an expression into a simpler equivalent form, and
the assumption machinery they consult. The core entry point is `Simplify`;
`SimplifyCount` exposes its complexity measure, `Assuming` / `$Assumptions` /
`Element` supply assumptions, and `TransformationFunctions`, `ComplexityFunction`
and `$SimplifyDebug` tune or trace the search.

## Simplify


**Logs of reciprocal squares need a real argument** (v0.6948). `Log[Sec[u]^2] -> -Log[Cos[u]^2]` and its seven siblings (`Csc`, `1 + Tan^2`, `1 + Cot^2`, `Sech`, `Csch`, `1 - Tanh^2`, `-1 + Coth^2`) are `Log[1/w] = -Log[w]`, which fails where `w` is a negative real: on `Re u = Pi/2 + k Pi` for `Cos[u]^2`. They are applied only when `u` is provably real. `Simplify[Log[Sec[u]^2] + Log[Cos[u]^2]]` stays as it is (the sum is `2 Pi I` at `u = Pi/2 + I`; it used to be `0`), and is `0` under `Element[u, Reals]`, `u > 0` or `-Pi/2 < u < Pi/2`.

**Approximate input: no numeric content, exact exponents** (issue #228). `Simplify` of an approximate expression runs the exact pipeline on its rationalisation (`2.7755575615628914*^-17` is `1/2^55`) and numericalises the answer. The integers that rationalisation produces are an artefact, and the exact answer's content and coefficients used to be numericalised verbatim: the sum of `E^(-t)` and `E^(-2 t)` terms in the issue came back as `7.7*^-50 (6.5*^48 - 1.7*^48 I + ...)/E^(2.0 t)`, which `Chop` turned into `0`. Now, before the numericalise, every sum that is a factor of the answer (or of a term of a top-level sum) is divided by the coefficient of its last term, and that coefficient goes into the content. When the product has only one such sum, as a numerator, the content is then multiplied back into that sum. A numeric content means nothing for approximate coefficients, so `Simplify[(0.5 + 0.135 I) E^((-0.05 - 1.3 I) t) + (0.5 - 0.135 I) E^((-0.05 + 1.3 I) t)]` is its input (it was `0.005 ((100. + 27. I) ... )`), and the issue's input gives `((0.5 - 0.135116 I) + (0.5 + 0.135116 I) E^t)/E^(2 t)`. With several sums, the content goes into the first numerator sum only when that is no more complex, so `0.5 (x - y) (x + y)` keeps its content. An answer that is not simpler than the input under SimplifyCount, measured on the approximate forms, is dropped and the input returned: `Simplify[2.0 (x + y)]` and `Simplify[1/(2.0 x + 3.0)]` are unchanged. This check applies only with the default ComplexityFunction. A symbolic exponent that was exact in the input stays exact (`E^(-2 t)`, not `E^(2.0 t)`) when no exponent of the input is approximate. The exact path is untouched, and inexact `Simplify` costs the same within about 1 % (instruction counts).

**Audit wave 6.** The inexact round trip keeps the base of `E^u` for a non-numeric `u`: `Simplify[E^(0.5 x) c]` is `c E^(0.5 x)` (it was `2.71828^(0.5 x) c`).

**Audit wave 4.** A relation the assumptions settle is decided as Refine decides it (`Simplify[x > 0, x > 1]` is True); `Re`, `Im`, `Conjugate`, `Abs` and `Sign` get the structural assumption rewrites (`Simplify[Abs[x]^2, x in Reals]` is `x^2`); a pure Boolean expression in at most 8 atoms is minimised by its truth table (`Simplify[(a && b) || (a && !b)]` is a).

**Factor's form of a product is always a candidate.** Factor is gated off
radicals and inputs with four or more generators, so the search could miss the
form Factor gives a product: `Simplify[-(b^(3/2) (-b + 2 c m + d y)^5)]` stayed
at SimplifyCount 22 although Factor gives `b^(3/2) (b - 2 c m - d y)^5` (20).
For any product the chain returns, the factors free of fractional powers
(with the coefficient) go to Factor together, the radical factors stay as they
are, and the result is taken when it scores strictly lower.

**Inputs that are already as simple as Simplify can make them are returned at
once** (issue #204). `Simplify[e]` with no options and `$Assumptions` `True`
returns `e` without the search when it is a monomial (an exact rational times
distinct free symbols to non-zero integer powers: `x^2/(b d)`, `-b/d`), a
*separated* polynomial (integer coefficients with content 1, positive integer
exponents, no symbol in two terms, some symbol of degree one: `b c - a d`,
`-1 + m + 2 p`; such a sum has nothing to collect and is irreducible), or a
product of free-symbol powers with rational exponents and integer powers of
separated sums on distinct symbol sets, when no base would score lower
written the other way round, no fractional coefficient or second reciprocal
factor could be multiplied into a sum to the power `1` or `-1`
(`((b c - a d)^5 x^2)/(b^(9/2) d^(11/2))`). These took 100-430 µs through the
search and now take under 1 µs; 3,800 random inputs of these shapes and next
to them give the same answers as the search.

**A many-term numerator is grouped by one variable with factored coefficients**
(issue #204). For a polynomial, or the numerator of a rational function, with at
least six terms in two to twelve variables, `Collect[num, v, Factor]` over the
denominator as it stands is a candidate for each variable `v`, taken when it
scores strictly lower. Plain `Collect` and `Factor` of the whole cannot reach
such a form when the numerator is irreducible. Rubi's 24-term numerator for
`(e x)^m (a + b x^2)^p (A + B x^2)/(c + d x^2)^3` was returned expanded over an
expanded denominator (303 leaves, more than its 288-leaf input); it is now
`((a^2 A d^3 (-3 + m) (-1 + m) - b^2 B c^3 (-1 + m + 2 p) (1 + m + 2 p) + ...) x^2)/(c^3 d (-(b c) + a d)^2 e (1 + m))`
(132 leaves).

Performs a sequence of algebraic and other transformations on an expression and
returns the simplest form it finds.

- `Simplify[expr]` — searches the built-in transformation collection and returns
  the candidate of minimum complexity.
- `Simplify[expr, assum]` — simplifies using the assumptions `assum`.

**The trig-rational stage presents its answer in multiple angles** (v0.7483, issue #292). The trig-rational stage (`TrigRationalTop`, `src/simp/trigrat.c`) computes in the single-angle basis. A compound argument is `TrigExpand`ed (`Sin[5 y]` becomes `16 Cos[y]^4 Sin[y] - 12 Cos[y]^2 Sin[y] + Sin[y]`), and the result is reduced modulo `Sin^2 + Cos^2 = 1`. It returns ahead of the bottom-up search, so its answer used to stay in that basis. `Simplify` of the gradient of `Integrate[x ((t x)^2 + 2 t x Sin[t y]) + y (Sin[5 t y] + (t x)^2 Cos[t y]), {t, 0, 1}]` was `{x^2 + 2 x Sin[y], x^2 Cos[y] + Sin[y] - 12 Cos[y]^2 Sin[y] + 16 Cos[y]^4 Sin[y]}`, and `Simplify` of that answer was smaller, so `Simplify` was not idempotent. On a win the stage now also tries the dual (Fourier) basis. The addends are grouped by their trig-free factor (`x^2`, `Log[x]`, `1`, ...), each group's trig polynomial is rewritten in `Cos[k.u]`, `Sin[k.u]` (or `Cosh`/`Sinh`), and the rewrite replaces the group only when it is strictly smaller. So `x Cos[2 y] + Log[x] Sin[3 y] + Sin[5 y]` is found while `x Sin[y]^2` beside it is kept. The result stays a flat sum. The rewrite is computed natively and exactly (`src/simp/trig_fourier.c`): each kernel is a binomial series of exponentials, a product is a convolution of sparse maps from integer frequency vectors to Gaussian-rational coefficients (GMP), and `k` is paired with `-k`. It costs microseconds where the rule-driven `TrigReduce` took 0.2 to 0.5 ms even on `2 Cos[y]^2 - 1`. It declines (keeping the group as it was) on inexact or irrational coefficients, on circular and hyperbolic kernels in one group, and past 4096 exponential terms. Simplify timings are unchanged: benchmark 03 and a dozen stage-winning and ordinary inputs are within noise of the previous build.

**Circular and hyperbolic functions of related arguments have a canonical form** (v0.7492, issue #274; stage `TrigMultipleAngle`, `src/simp/simp_trig_multiangle.c`, right after `ConstantFieldTrig`). This stage takes the kernels `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc[p]`, the hyperbolic `Sinh`/.../`Csch[p]`, and `E^q` with `q = A + I B`, which counts as the hyperbolic argument `A` and the circular argument `B`. Their arguments are sent through the Risch structure theorem (Bronstein, Cor. 9.3.1). `rt_lattice_build` (`src/calculus/risch_tower.c`) returns the Z-lattice of each family's arguments modulo constants. Its generators `g_j` are Q-linearly independent modulo constants, so their kernels are algebraically independent, and every argument is `Sum n_j g_j + c` with integers `n_j` and an exact constant `c`. Over several variables, "modulo constants" means the gradient, encoded as a single `Risch`RationalSpan` over fresh multipliers. The variables are the non-`Constant` symbols and the calls of non-`NumericFunction` heads (`t[1]`, `f[y]`). Every kernel then becomes a polynomial in `s_j = Sin[g_j]` and `c_j = Cos[g_j]` (or `Sinh` and `Cosh`), built with the Chebyshev recurrences and angle addition. `Cos[c]` and `Sin[c]` enter as coefficients, so `Sin[x + Pi/3]` reads `Sqrt[3]/2`. Every other atom is an independent generator. The polynomial is reduced modulo `c_j^2 = 1 - s_j^2` (circular), `c_j^2 = 1 + s_j^2` (hyperbolic), `I^2 = -1` and `Sqrt[k]^2 = k`. Those relations have pairwise coprime leading monomials, so they form a Groebner basis and the reduced numerator is canonical. Its `0` proves the input is `0`. Soundness does not depend on the generators being independent: substituting their values is a ring homomorphism, and independence only makes the decision complete. A denominator that reduces to `0` (a `0/0`) is declined. The arithmetic is native (`MPoly` over Z, GMP) and runs without the evaluator, abort-protected and polled for `TimeConstrained`, with at most 400000 terms per polynomial and multiples up to 256. A nonzero canonical form, rendered in multiple angles where that is smaller (`trigrat_contract`), replaces the bottom-up search only on inputs of at least 200 leaves, and only when it is strictly smaller. It is never used for an input with `E^q` kernels. Smaller inputs keep the search's forms. `Simplify[Det[Table[{Sin[t[i]], Sin[2 t[i]], Sin[3 t[i]], Sin[4 t[i]], Sin[5 t[i]], Sin[t[i]]^5}, {i, 6}]]]` went from more than 60 s to `0` in 0.04 s; its hyperbolic twin is `0` in the same time.

**The exponent / argument normal form is O(n log n)** (v0.7492). Before the chain, `Simplify` gives slots in the same place that share an expansion their factored form (`a^(3 (-1 + e)) - a^(-3 + 3 e)` is `0`). It used to find each slot's twins by scanning every slot. It now sorts the slots by hashes of their place and expansion, and looks them up by `(parent, position)`. On the 6×6 determinant above, about 4,300 argument slots took 0.28 s of a 0.31 s call; they now take milliseconds.

**An exponential kernel is an ordinary generator.** `E^u` (or `b^u` for a positive rational `b`, with `u` non-numeric) is treated like `Exp[u]` or `Sin[u]` by the Factor-family gate. It is not treated as a radical. It is also a Collect target, which `Variables` alone does not provide, since it reports `E^x` as `x`. A common exponential factor is therefore pulled out instead of losing to the `ExpToTrig` form: `Simplify[C[1] E^x + C[2] x^2 E^x]` is `E^x (C[1] + x^2 C[2])`, where it was `(C[1] + x^2 C[2]) (Cosh[x] + Sinh[x])`. In the same way `Simplify[a E^x + b E^x]` is `(a + b) E^x` and `Simplify[Exp[x + 2 I Pi n] - Exp[x]]` is `E^x (-1 + E^((2*I) n Pi))`.

**Nested constant radicals among the coefficients** (v0.6507). A rational function whose coefficients carry a nested constant radical (`Sqrt[3/4 - 1/Sqrt[2]]`, `Sqrt[1 + Sqrt[2]]`) takes its normal form over the number field of its coefficients (`Together[..., Extension -> Automatic]`, see Together) when that scores lower, then the bottom-up polish. The general search cannot see the relations between such atoms. The 4639-leaf input of issue #133 over `Q(I, Sqrt[2], Sqrt[3/4 - 1/Sqrt[2]])` ran past 20 s; `Simplify` and `FullSimplify` now give `1 + Sqrt[2] x` in 0.08 s. `Simplify[(x^2 - 1 - Sqrt[2])/(x - Sqrt[1 + Sqrt[2]])]` is `Sqrt[1 + Sqrt[2]] + x`.

**Residuals of antiderivatives: four kernels that were not independent** (v0.6924; found by benchmark 267, `Simplify[D[F, x] - f]` over the integration benchmarks' answers). Each is an exact identity, and each made `D[F, x] - f` of correct answers stay non-zero:
- *Logs over their content* (`simp_log_expand_content`, a score-gated candidate in the log pipeline and the search seeds): `Log[c w] = Log[c] + Log[w]` for the positive rational content `c` of a sum or product, `Log[w^p] = p Log[w]` for rational `-1 < p <= 1`, both valid for every complex `w` on the principal branch. `Simplify[Log[2] + Log[1 + x] - Log[2 + 2 x]]` and `Simplify[1/Log[Sqrt[x]] - 2/Log[x]]` are `0`; `Log[x^2] - 2 Log[x]` and `Log[1/x] + Log[x]` (false on part of the plane) are not touched, and a lone `Log[2 + 2 x]` keeps its form.
- *Euler's formula at trig-rational kernelisation*: beside circular functions of `u`, `E^(k I u + v)` is `E^v (Cos[u] + I Sin[u])^k`, and beside hyperbolic ones `E^(k u + v)` is `E^v (Cosh[u] + Sinh[u])^k`. `E^(-2 I x)` and `Cos[x]` were independent kernels, so the PolyLog antiderivative of `x Tan[x]` did not verify. Only the trig kernels of the rational function count (those reached through `Plus`, `Times` and `Power`): a `Cosh[x]` inside an opaque `Log[...]` does not make `E^(-x)` beside it `Cosh[x] - Sinh[x]`.
- *The reducible 2F1 family* (special-function engine pass): when `c = b + 1`, `F(a + 1, b; b + 1; z) = (b (1 - z)^(-a) - (b - a) F(a, b; b + 1; z))/a` (from `(theta + b) F = b (1 - z)^(-a)`, valid on the principal branch), so integer-spaced members are written onto the one with the least `a`. Every antiderivative of `x^m (u + v x^n)^p` written as a 2F1 is of this family.
- The special-function engine builds its contiguous-relation matrices under the arithmetic-warning mute (v0.6926): a step that divides by zero is a decline, so its `Power::infy` neither prints nor trips an enclosing `Check`.
- *Sinc* is written onto `Sin[z]/z` beside `Sin`, `Csc`, `Tan` or `Cot` of the same `z` (and `D[SinIntegral[z], z]` is now `Sin[z]/z`).
- *Transcendental atoms beside an algebraic function field* (v0.6933; placement v0.6934): when the expression is rational in radicals of `x`, `Root` constants and transcendental atoms (`Log[-1 + 3 x]`, `ArcTan[...]`, `E^...`), the atoms are replaced by fresh independent indeterminates and the zero test is rerun over the radical function field (or the `Root`-constant canonical form). A rational identity in independent indeterminates holds after any specialisation, so a `0` there is a proof; any other result is discarded. It is used only for `0`, only at the top level, not when an atom sits inside a radicand beside a `Root` constant (v0.6944: inside a radicand with flat constants, `(-2 + 2 Log[3 + 3 x])^(5/4)` beside `2^(3/4)`, the atom is a variable of the radical function field and the decision takes milliseconds), and not when the atoms are visibly dependent: two distinct atoms of one special-function head (contiguous `AppellF1[1/4, ...]` and `AppellF1[5/4, ...]`), or two powers of one base whose exponents share a term (`E^(x + x^2)` beside `E^(x^2)`, `E^x` beside `E^(3 x)`). It runs after `TogetherExtension` and `TrigRationalTop`, and only where they give no `0` (on their non-zero result, or before the bottom-up search when both decline): placed before them, it spent up to seconds declining on residuals they decide in milliseconds (`x (-3 + 2 x)^(1/4) Log[1 + 3 x]`, 2 ms -> 1.3 s; `-2 E^x/(1 + 2 E^(3 x))`, 0.06 s -> a 10 s timeout). The residual of the `Root`-constant antiderivative of `x Log[-1 + 3 x]/(1 + x)^(1/4)` went from a 20 s timeout to `0` in 0.1 s; changing the `Root` index or adding `Log[-1 + 3 x]/100` is not `0`.
- *A vanishing factor of a late stage's product* (v0.6935): the zero deciders at the head of the core chain see only the input, so `TogetherExtension`, `TrigRationalTop` or the bottom-up search could return a product with a sum factor that only they recognise as `0`, such as `x Sqrt[2 + 3 x] (-Log[3] - Log[2 + x] + Log[6 + 3 x])` or `(-1 - 3 E^x + E^x (3 + E^(-x)))/(3 + E^(-x))^(1/6)`. `Simplify` was then not idempotent: `Simplify` of its own answer gave `0`. After the post-passes, each sum factor (or positive integer power of one) of such a product is simplified once more with the same options, and only an exact `0` is taken: one zero factor makes the product `0`, while any other rewrite of a factor would change the answers callers see. The check goes one level deep only (the factors' own `Simplify` calls do not look again) and runs within the same call deadline; each factor's `Simplify` is held to the larger of 1 s and the time the call has already spent, so the check at most doubles a call's cost beyond its first second.
- *Root constants, rational-angle trig constants and shifted kernels* (v0.6938). Four routes by which residuals with exact constants escaped the deciders:
  - A bare constant `Root` object now asks the constant-field pre-pass for its decision (`0` or nothing; its rewrite is not used). The pre-pass had run only on nested radicals, so `Root[2 - 2 #1^3 + #1^6 &, 3]` beside `(1 + x)^(1/3)`, which lies in `Q(2^(1/3), I Sqrt[3])`, went to the general search and timed out. Transcendental atoms (`Log[1 + x^2]`) are indeterminates of that decision, including an atom inside a radicand (`Sqrt[-56 + 56 Sqrt[2] + 56 Log[x] + 56 Log[x]^2]`).
  - `Root` objects whose roots tie in real part (all four roots of `t^4 + 3145728 t^2 + 2^38` are purely imaginary) are ordered by exact comparisons of algebraic numbers when the ball enclosures cannot separate them; before, the tower declined on them.
  - `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc` of a rational multiple of `Pi` are read as the algebraic numbers they are (`Cos[Pi/7]`, via `flint_qqbar_canonical`) for a zero decision over their number field (stage `ConstantFieldTrig`). Only `0` is taken: a non-zero answer keeps its trig spelling.
  - Kernels at a constant shift that is not a rational angle (`Tan[1 + x]`, `Sec[1 + x]`, `E^(2 + 3 x)`) are decided after the bijective change of variable `x -> x - s`: the trig-rational stage, then a `Simplify` of the shifted form, one level deep and bounded by the larger of 0.5 s and the time the call has spent (stage `TrigRationalShifted`). Only `0` is taken: a non-zero form mapped back stood in for the bottom-up search, which finds the zeros of other residuals. Kernels left at a second constant phase after the shift (`Sec[1 + x]` beside `Tan[x]`, from `Tan[1 + x]` beside `Sec[2 + x]`; `E^(-I + I x)`) are written over fresh indeterminates (v0.6943): with `c0` the gcd of the rational phases, `Cos[m c0] = (W^m + W^-m)/2`, `Sin[m c0] = (W^m - W^-m)/(2 I)` and a constant `E^(I m c0) = W^m` for `W = E^(I c0)`, and hyperbolic phases over `V = E^c0`. An identity in `W`, `V` holds at their values, and `E^(I c0)`, `E^c0` are algebraically independent transcendentals (Lindemann-Weierstrass), so the decision loses nothing.

  Benchmark 267 residuals that timed out at 10 s and now give `0` in milliseconds: the `Root` antiderivative of `(1 + x)^(1/3) Log[1 + x^2]`, the pseudo-elliptic `Log` answers over `Sqrt[-4 + x^4]`, the reference system's answer to `1/(x^7 - 1)`, FriCAS's `ArcTan` answers over `Log[x]` with nested constants, and Mathilda's answers over `Tan[1 + x]`.
- *A radical inside a radicand, rationalised* (v0.6964; stage `InnerRadical`, after `ConstantFieldTrig`). FriCAS's `ArcTan[c/(k Sqrt[A + B Sqrt[1 + x]] + M)]` answers give residuals with a radical of a radicand that is itself a radical, which every field engine declines. When every such inner radical is of one class, `(alpha v + beta)^(1/Q)` or, for a square root, `Sqrt[a v^2 + beta v + gamma]`, in one variable `v` (a symbol, or a transcendental atom such as `Log[1 + 2 x]`, abstracted as an independent indeterminate), the change of variable `v = (s^Q - beta)/alpha` (Euler's `v = (s^2 - gamma)/(beta + 2 Sqrt[a] s)` for the quadratic) makes `K(v, y)` the rational field `K(s)`, and the outer radicals become radicals of polynomials in `s`, decided by the radical function field over the constant tower. Each radical of the class goes to its principal value on the region the substitution maps onto, so a `0` is a proof; only a `0` is taken. FriCAS's answer to `1/(Sqrt[1 + x] (2 + x^2))` (constants `Sqrt[3 + Sqrt[3]]`, `12^(1/4)`) went from a 10 s timeout to `0` in 0.1 s; with one coefficient changed it is not `0`.

**The number field of the constants, built as a tower** (v0.6917). An input whose constants include a nested radical has its constant field `K` built exactly, one atom at a time, inner atoms first (`src/simp/simp_constfield.c`; `Internal`ConstantField` shows it). Each atom is a root of a polynomial over the field so far: `y^q - rho` for a radical `rho^(1/q)` (`rho` computed in that field, not from the radicand's expression tree), the polynomial of a `Root` object, `y^2 + 1` for `I`. That polynomial is factored over the field by Trager's norm method. The norm is the characteristic polynomial of `y + s theta` on `K[y]/(F)`, squarefree for a small shift `s`; it is factored over Z, and the factor that vanishes at the atom's principal value is chosen. The choice is made on rigorous ball enclosures: the candidates are coprime, so exactly one ball contains 0 at a high enough precision. A linear factor means the atom is an element of `K`, a proved denesting. Otherwise the atom is a new generator, with primitive element `y + s theta`. A square root that is not in `K` is also tried as `Sqrt[c]` times an element of `K`, for `c` a product of the primes of its norm and of `-1`. That covers squares in a quadratic extension. The search only affects how the answer is written: the field is the same either way. Every constant is then written over the tower basis (products of the generators). Simplify uses this field in three ways:
- **Zero recognition.** The radical function field `K(x)[Sqrt[q1], ...]` over this `K` (`nfrat_radical_normal_form_in`) decides whether the input vanishes. The constants inside a radicand are written canonically first, so radicands that are equal in `K` are one generator. This is the motivating case: `Simplify[D[F, x] - f]` for the GeneralisedGoursat antiderivative `F` of `(34 + 9 Sqrt[2] + 6 Sqrt[23 + 17 Sqrt[2]] + 7 x)/((-26 - 18 Sqrt[2] + 6 Sqrt[82 + 58 Sqrt[2]] + 2 (1 + 3 Sqrt[1 + Sqrt[2]]) x + x^2) Sqrt[-56 - 30 x + x^3])`, whose constants are large nested radicals in a field of degree 16, is `0` in 0.05 s. Before, it ran for minutes: the qqbar field build of the old route rejected the atoms, and the per-node search then did expression-level radical arithmetic. For the Trager antiderivative it is `0` in 0.03 s; it was 49 s and not 0. At the top level this runs as a pre-pass: an exact `0` is the answer, and a rewrite becomes the expression the rest of the pipeline works on. Sub-nodes of the general search use only the decision, and only for sums. A sum whose value at one complex point provably is not 0 (a ball that excludes 0) is not tested.
- **Compact constants.** At the top level, the normal form, the canonical form over `K` of a rational function, and the input with every constant written over the tower basis compete, and the lowest score wins. A constant written without `I` is never rewritten through `I`. `Simplify[F]` for the Goursat antiderivative goes from 925 to 238 leaves in 0.46 s (it ran past 120 s).
- **Denesting.** `Simplify[Sqrt[3 + 2 Sqrt[2]]]` is `1 + Sqrt[2]`, `Sqrt[5 + 2 Sqrt[6]]` is `Sqrt[2] + Sqrt[3]`, `Sqrt[-3 - 2 Sqrt[2]]` is `I (1 + Sqrt[2])` (the principal branch), `(26 + 15 Sqrt[3])^(1/3)` is `2 + Sqrt[3]`, `(3 + 2 Sqrt[2])^(1/4)` is `Sqrt[1 + Sqrt[2]]`, `Sqrt[1 + 2 I Sqrt[2]]` is `Sqrt[2] + I` and `Sqrt[23 + 17 Sqrt[2]] - (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]]` is `0`. `Sqrt[1 + Sqrt[2]]` and `Sqrt[2 + Sqrt[2]]` stay as they are.

`Internal`ConstantFieldDecide[e]` is that zero decision alone: `0` when `e` vanishes over the radical function field over `K` (transcendental atoms as indeterminates), else `$Failed`, which proves nothing (a test hook, v0.6964).

The principal branch is never given up: `(-26 - 15 Sqrt[3])^(1/3)` stays itself, because its principal value is `(2 + Sqrt[3]) (-1)^(1/3)`, not the real cube root `-2 - Sqrt[3]`. The cube-root denester (`simp_cuberoot`, Pattern A) used to return the real root for a negative radicand; it now declines then. The engine declines on a field degree above 64, on a constant it does not read exactly (`Sqrt[Pi]`), or when no enclosure decides a branch.

**Powers of sums and of negative numbers; a sum's quotient terms** (v0.6225, #126 second follow-up).
- *Content of a power's base* (`PowerContent`): a sum under a non-integer exponent sheds its positive rational content, `(c u)^e = c^e u^e` (valid for `c > 0`, any `u`, `e`). `Simplify[(4^eps (a + b)^eps)/(4 a + 4 b)^eps]` is `1` (it stayed as it was), `Simplify[(4 a + 4 b)^eps]` is `4^eps (a + b)^eps` and `Simplify[Sqrt[4 a + 4 b]]` is `2 Sqrt[a + b]`, as in the reference; ties go to the rewrite. The sign stays inside: `(-4 a - 4 b)^e` would become `4^e (-a - b)^e`, which costs more and is not taken.
- *A number out of a negative base's exponent* (`NegativeBasePower`): `c^(k + r) = c^k c^r` for a negative rational `c` and an exact `k`, ties included: `Simplify[(-1)^(2 + n) a]` is `(-1)^n a`, `Simplify[(-1)^(1 + x) a]` is `-(-1)^x a`, `Simplify[-((-4)^(-1 + x) 3^x)]` is `(-3)^x 4^(-1 + x)`.
- *Quotient terms of a sum*: when no whole-expression form beats a rational sum, each term with a sum denominator is simplified on its own, so the v0.6175 tie rule reaches it: `Simplify[((4 - 4 eps) y)/(-1 + y^2) + z]` is `(-4 (-1 + eps) y)/(-1 + y^2) + z`. A strictly simpler combined form still wins (`((6 - 6 a) b)/(1 + b) + c/(1 + b)` is `(6 b - 6 a b + c)/(1 + b)`).
- *A child's win that the parent's evaluation undoes* is dropped by the bottom-up pass: `(-4 a - 4 b)^e` alone simplifies to `(-4 (a + b))^e`, but in a product `Times` rewrites that as `4^e (-a - b)^e`, so `Simplify[(-4 a - 4 b)^eps/(a + b)^eps]` returned a costlier form (SimplifyCount 23 from 20). It is now unchanged, as in the reference. A child rewrite that is costlier by design (a special-function canonical form) is kept.
- `Simplify[(-2)^x/2]` is `(-1)^x 2^(-1 + x)`, by evaluation (see Times).

**A product numerator over a sum takes its Factor form on a tie** (v0.6175, #126 follow-up). `Simplify[((4 - 4 eps) y)/(-1 + y^2)]` is `(-4 (-1 + eps) y)/(-1 + y^2)` (LeafCount 13; it stayed at 14), as in the reference. The numerator is factored over the denominator as it stands (Factor of the whole also splits `-1 + y^2` and costs more), from the input and from its Together form, and a fraction with a sum denominator is decided by the rational pipeline, ties included. A numerator that is a bare sum keeps its form on a tie, as in the reference: `(2 - 2 a)/(1 + b)` and `(1 + x)/(1 - x)` stay. Such a fraction as one term of a sum (`... + z`) is simplified term by term since v0.6225.

**Ties follow the reference's candidate set** (v0.6172). Over a new 600-expression random corpus (products of signed binomials and monomials, powers, quotients and sums), outputs identical to the reference rose from 390 to 439.
- A sign-only rewrite of a product now wins a tie when it changes the numeric content: `Simplify[(3 - d) y]` is `-((-3 + d) y)` and `(1 - a) (-2 + 3 eps)` is `-((-1 + a) (-2 + 3 eps))`.
- A pure re-orientation that keeps the content is still vetoed. `(5 - 3 z)^2 x z` is unchanged.
- The veto applies only while the input is still the best candidate. Once Expand has beaten the input, the tie is Factor's: `(2 - D) (3 - D)` is `(-3 + D) (-2 + D)`.
- For a quotient, every sign-only rewrite of the input is vetoed: `(1 + x)/(1 - x)` stays.
- The paired sign flip of the input's factors is no longer a candidate (the reference has no such move), and the final paired flip needs a strict improvement: `(-2 + 6 x) (-4 - 3 a)` is `-2 (4 + 3 a) (-1 + 3 x)`, as in the reference.
- Factor's negative content moves into a factor only when Factor did not already write that factor as the input does: `-7 x (7 d - 6 x)` stays as it is, though `7 x (-7 d + 6 x)` scores lower.
- A result never gains a termwise-divided sum factor that the input did not have; such a factor is put back over its denominator. `(18 - 6 n^2 + n^4)/(96 n^2)`, `a b (2 x - 3)/x` and `(1 + x^3)/(2 x)` stay as they are; before, they became `(-6 + 18/n^2 + n^2)/96`, `a b (2 - 3/x)` and `(x^-1 + x^2)/2`. The rule does not apply when the input already has such a factor (`a (b + c/x)` is kept), and a divided-sum input is kept on a tie (`2/x + 4 x`).
- A number times one sum over a monomial takes the expanded numerator on a tie: `(-2 (-1 + x))/y` is `(2 - 2 x)/y`, `-((-3 + d)/x)` is `(3 - d)/x`.
- A product with a sum in its denominator is also simplified as a whole fraction, so its Together/Factor form competes with the component split.

**Factor wins a tie when it refines a product** (v0.6164, #126). On a polynomial whose input is already a product, `Factor`'s result is taken at *equal* `SimplifyCount`, not only on a strict improvement, provided it changes the factorisation (pulls out content or splits a factor) rather than only moving signs between factors: `Simplify[(4 - 4 eps) y]` is `-4 (-1 + eps) y` (both score 8; `LeafCount` 6, not 7), `Simplify[(6 - 6 a) b c]` is `-6 (-1 + a) b c`, `Simplify[(4 - 4 eps) y + z]` is `-4 (-1 + eps) y + z`, as in the reference. A strictly cheaper unfactored form still wins (`4 - 4 eps`), a sign rearrangement does not (`(5 - 3 z)^2 x z` and `(3 - 2 a)^2 y` are unchanged), and a tie with a *sum* input stays with the sum, so the final common-factor lift still reaches its cheaper partially-factored forms. Factor's negative content moves into a Plus factor when that is strictly cheaper (`Simplify[5 y - 3 y^2]` is `(5 - 3 y) y`), the paired sign flip of the input's factors is a search candidate (`(-2 + 6 x) (-4 - 3 a)` → `(4 + 3 a) (2 - 6 x)`), and the final paired sign flip is kept only when it is no more complex (`-2 (-2 + eps) (-2 + x)` no longer becomes `-2 (2 - eps) (2 - x)`, score 15 vs 11). Over a 400-expression random corpus of polynomial products and sums, the outputs identical to the reference rose from 308 to 355, with no output more complex than before.

**A numeric content comes out of a sum on a tie** (v0.6147, #122). The final lift that takes a shared factor out of a top-level sum (kept when no more complex) now also takes a numeric content other than 1. `Simplify[2 + 2 x]` is `2 (1 + x)`, `Simplify[2 x + 4 y^2]` is `2 (x + 2 y^2)`, `Simplify[1/2 + x/3]` is `(3 + 2 x)/6`, `Simplify[2 Sqrt[2] + 2 x]` is `2 (Sqrt[2] + x)`, as in the reference; a symbolic content (`a + a x`) already came out. A content whose lift costs more stays (`3 + 6 x`). In an approximate sum the lift still needs a shared algebraic factor, so `Simplify[2. + 2. x]` is unchanged, as in the reference.

**Integer exponent content moves into an exact base** (v0.6146). After the search, `b^(g a)` with `b` an exact positive number and `g >= 2` the gcd of the exponent's integer coefficients becomes `(b^g)^a` when that is no more complex: `Simplify[4^(-2 + 2 e)]` is `16^(-1 + e)`, `Simplify[2^(4 x)]` is `16^x`, `Simplify[2^(2 x) 3^(2 x)]` is `36^x`, `Simplify[2^(2 x + 2)]` is `4^(1 + x)`, as in the reference. A rational coefficient in the exponent (`2^(x/2 + 1/2)`) leaves the power alone. FeynCalc compares its Feynman-parameter prefactors in this form (FCFeynmanParametrize ID11).

**A Gamma ratio is not traded for a duplication formula that scores worse** (v0.6146). The special-function engine accepts a rewrite that removes kernels while raising the score only when a whole function family disappears (three `StruveH` becoming one `Gamma`) or every kernel goes. Legendre's duplication took `Gamma[-2 + 2 e]/Gamma[-2 + e]` (score 17) to `2^(-3 + 2 e) (-2 + e) Gamma[-1/2 + e]/Sqrt[Pi]` (26), keeping a `Gamma`; that ratio is now returned unchanged, as in the reference.

**A number factor may distribute** (v0.6140). The multiplicative splitter simplifies variable-disjoint factors separately. When the only thing it splits off is a number other than ±1, sitting in front of a product with a sum factor, the whole product is simplified as well and kept when strictly simpler. So `Simplify[(a + 3 b)/(3 b)]` is `1 + a/(3 b)`, as in the reference (it was `(3 + a/b)/3`), while `4 (-1 + z^2)/(z (1 + z^2))` keeps its 4 in front.

**Polynomial equations among the assumptions** (v0.6139). Each polynomial equation in the assumptions (positional or `Assumptions ->`) reduces the result. For each variable order, Simplify takes the `PolynomialReduce` remainder against the equations and simplifies it. A candidate is kept when it is no more complex than the plain answer, or strictly less complex for later orders. `Simplify[x[1] + x[2], x[1] + x[2] == 1]` is `1`, and `Simplify[x^2 + y, x == y]` is `y (1 + y)`, as in the reference.

**Exponent and argument normal form** (v0.6007), applied before and after
the search:
- A compound exponent, or a compound argument of an ordinary head, that equals
  another one in the same place after `Expand` takes the factored form of the
  expansion, as the reference writes it. So `a^(3 (-1 + e)) - a^(-3 + 3 e)` and
  `g[2 (1 + e)] - g[2 + 2 e]` are `0`, and `a^(3 (-1 + e)) b + a^(-3 + 3 e) c` is
  `a^(3 (-1 + e)) (b + c)`.
- An exponent whose expansion is strictly smaller is expanded:
  `la^(2 + 2 (-1 + e))` is `la^(2 e)`.
- A lone `a^(3 (-1 + e))` keeps its form.
- Numeric powers with symbolic exponents across the whole expression are
  written over one coprime basis, found by gcds (no factoring, so huge bases
  are cheap). `(-a)^x` counts as `(-1)^x a^x`.
  - Each basis power `b^t` is held as an opaque generator while the search
    runs, so the equal-exponent merge cannot fold it back.
  - `2^(2 - 2 e) 5^(1 - 2 e) (1 - 2 e) + 10^(1 - 2 e) (-2 + 4 e)` is then `0`.
    So is FeynCalc's `FactorList2` check, a sum of products of big prime powers.

`Simplify` runs a bounded heuristic search: it repeatedly applies a battery of
transforms to the expression and its subexpressions, scores every candidate with
a complexity measure, and keeps the lowest-scoring form. Transforms compose
across rounds, and a candidate that scores worse than its parent is pruned before
it can seed the next round.

**Features**:
- `Protected`. **Not** `Listable`: a `List` in the assumption position is a
  conjunction of facts (see below), not a threading axis.
- The built-in transformation collection tries `Together`, `Cancel`, `Expand`,
  `Factor`, `FactorSquareFree`, `Apart`, `TrigExpand`, `TrigFactor`, a
  `TrigToExp`/`ExpToTrig` roundtrip, and per-variable `Collect`, keeping the
  smallest result.
- **Circular and hyperbolic forms are kept.** No candidate may introduce an
  exponential that the input of the `Simplify` call lacks: none at all when the
  input has no `E^u`, and no complex `E^(I u)` when it has only real ones.
  `TrigToExp` still seeds the search, so an exponential intermediate that
  collapses to an exponential-free form still wins
  (`Simplify[Log[Cosh[x] + Sinh[x]] - x, x > 0]` is 0, and so is
  `Simplify[Log[E^(I x)] - Log[Cos[x] + I Sin[x]]]`). The roundtrip may not
  fold an exponential factor into a complex trig argument either. So
  `Simplify[Cos[x] + I Sin[x]]`, `Simplify[Cosh[x] + Sinh[x]]` and
  `Simplify[ExpToTrig[E^(I x)]]` are left as they are, as in the reference,
  even though the exponential form is smaller. `Simplify[E^(-t) (Cos[2 t] + I
  Sin[2 t])]` is `(Cos[t] + I Sin[t])^2/E^t`. Mixed inputs still convert:
  `(Cosh[x] + Sinh[x])/E^x -> 1`, `E^(2 x) + Cosh[x] + Sinh[x] -> E^x + E^(2 x)`.
  `FullSimplify` offers `TrigToExp` as one of its own transformation functions,
  so `FullSimplify[Cos[x] + I Sin[x]]` is `E^(I x)` and
  `FullSimplify[Cosh[x] - Sinh[x]]` is `E^(-x)`.
- The default complexity measure is `SimplifyCount` — total subexpression count
  plus the decimal-digit count of integer leaves — so `100 Log[2]` is preferred
  over its expanded `Log[2^100]` form.
- **`Root[...]` objects** are treated as the constant algebraic numbers they are:
  a qqbar pre-pass canonicalises constant-algebraic subexpressions
  (`Simplify[Root[1+#^4&,2]^3 + Root[1+#^4&,2]]` → `I Sqrt[2]`), and an expression
  whose coefficients are `Root` objects is simplified without the multivariate
  blow-up that treating each `Root` as a polynomial generator once caused. A
  rational-function identity with `Root` coefficients collapses to `0` when the
  `Root`s are radical-expressible (degree ≤ 4, or a binomial); e.g.
  `Simplify[D[Integrate[Sqrt[Tan[x]], x], x] - Sqrt[Tan[x]]]` → `0`.
- Threads manually over `List`, `Equal`, `Unequal`, `Less`, `LessEqual`,
  `Greater`, `GreaterEqual`, `And`, `Or`, and `Not`, carrying any options through
  into each sub-call.

```mathematica
In[1]:= Simplify[(x - 1)(x + 1)(x^2 + 1) + 1]
Out[1]= x^4

In[2]:= Simplify[3/(x + 3) + x/(x + 3)]
Out[2]= 1

In[3]:= Simplify[a x + b x + c]
Out[3]= c + (a + b) x

In[4]:= Simplify[Sin[x]^2 + Cos[x]^2]
Out[4]= 1

In[5]:= Simplify[2 Tan[x]/(1 + Tan[x]^2)]
Out[5]= Sin[2 x]

In[6]:= Simplify[(E^x - E^(-x))/Sinh[x]]
Out[6]= 2

In[7]:= Simplify[{Sin[x]^2 + Cos[x]^2, 3/(x + 3) + x/(x + 3)}]
Out[7]= {1, 1}
```

### Specialised transformations

Beyond the generic algebraic transforms, `Simplify` reaches a number of
canonical forms that the generic pipeline alone does not:

- **Cross-base radical fusion** — distinct positive-integer radicals sharing an
  exponent are combined inside a `Times`.
- **Roots of unity** — `(-1)^(p/q)` and `E^(I p Pi/q)` atoms are reduced modulo
  the relevant cyclotomic polynomial.
- **Exact trig at rational multiples of Pi** — `Sin`/`Cos`/`Tan`/`Cot`/`Sec`/`Csc`
  of `r Pi` (`r` rational) is an algebraic number (built from the root of unity
  `exp(I pi r)`), extending exact closed forms past the small-denominator tables.
  A variable-free product or combination folds to its exact value:
  `Cos[Pi/7] Cos[2 Pi/7] Cos[3 Pi/7] -> 1/8`,
  `Tan[Pi/7] Tan[2 Pi/7] Tan[3 Pi/7] -> Sqrt[7]`, and `RootReduce[Sin[Pi/7]]`
  is an exact `Root[...]`.
- **Special functions** (`src/simp/simp_sf_engine.c`; derivations in
  [`docs/design/simp_special_functions.md`](../../design/simp_special_functions.md)).
  Special functions whose shift arguments differ by integers form *families*
  tied by exact recurrences. Each family is rewritten onto one basis:
  `{C[m]}` for Gamma-type families, `{C[m], C[m+1]}` for three-term families.
  Canonical generators, reflections and Wronskian pairs are applied too. A
  rewrite is kept when it strictly lowers the complexity, or when it eliminates
  special-function kernels at a bounded score cost. Covered:
  - **Bessel J/Y/I/K** contiguous orders (DLMF 10.6.1, 10.29.1). For an order
    outside `1/2 + Z` this is a complete zero test. Also:
    - the Casoratians `J[m+1] Y[m] - J[m] Y[m+1] = 2/(Pi z)` and
      `I[m+1] K[m] + I[m] K[m+1] = 1/z`;
    - `BesselK` evenness;
    - integer-order reflection under `Element[n, Integers]`.
  - **Gamma** and the ratio heads **Pochhammer, Beta, Binomial, Factorial**
    (onto Gamma), incomplete **Gamma[a, z]**, **LogGamma** and **BarnesG**.
    Also Euler reflection and Gauss multiplication. `Simplify[Gamma[x+2]/Gamma[x]]`
    → `x (1 + x)`, `Simplify[Beta[a, 1 - a]]` → `Pi Csc[Pi a]`, and Pascal's rule
    closes. Factorial-only input is left to the FactorialRules pass.
  - **PolyGamma** (integer order), **HarmonicNumber**, **HurwitzZeta**,
    **Zeta[s, a]**, **LerchPhi**: shift recurrences, PolyGamma reflection and
    multiplication, and the Riemann functional equation.
  - **PolyLog**: reflection and duplication. Landen needs `u < 1` and inversion
    needs `u < 0` proved, because both fail on a real half-line.
  - **Erf/Erfc/Erfi**, Erf[z0, z1], **InverseErf/InverseErfc**,
    **ExpIntegralE** (order recurrence), **LogIntegral/ExpIntegralEi**,
    **Si/Ci/Shi/Chi** and **Fresnel S/C**. `CosIntegral[-x]` and
    `CoshIntegral[-x]` reflect under `x > 0`.

  - **Orthogonal polynomials**: three-term recurrences in the degree, valid at
    non-integer degree, for **LegendreP/Q** (and associated P), **ChebyshevT/U**,
    **HermiteH** and **LaguerreL**. Generalized LaguerreL uses a 2-D (n, a)
    lattice. Also:
    - the Legendre P/Q Casoratian `1/(n+1)`;
    - `T = (U[n] - U[n-2])/2` and the Laguerre `a = 0` embedding (so the
      Chebyshev and Laguerre ODEs close);
    - class-preserving reflections, and integer parity under assumptions.
  - **Airy** Wronskian `Ai Bi' - Ai' Bi = 1/Pi`, the **StruveH** inhomogeneous
    recurrence and ODE, **WhittakerM/W** k-recurrences, and **Fibonacci/LucasL**
    (numbers and polynomials, every n) with `F[n+1] L[n] - F[n] L[n+1] = 2 Cos[Pi n]`.

  - **Hypergeometric** 2F1/1F1/0F1 (through `HypergeometricPFQ`) and
    **HypergeometricU**. Covered:
    - the parameter lists are canonically ordered;
    - contiguous lattices: 2F1 in a, b and c, 1F1 in a and b, 0F1 in b, U in a.
      Their shift matrices are derived from the ODE and the raising operators in
      θ = z d/dz, so the hypergeometric ODEs and the Gauss relations close;
    - Kummer for 1F1 and for U;
    - Euler and Pfaff for 2F1, under `z < 1`.
  - **EllipticK/E**: Legendre's relation (`... = Pi/2`, at any m).
  - **ProductLog**: `W E^W = z`, `E^(k W) = (z/W)^k`, `Log[W] = Log[z] - W`, and
    `ProductLog[u E^u] = u` for u real, `u >= -1`.
  - **QPochhammer**: the n-shift `(a; q)_{n+1} = (a; q)_n (1 - a q^n)`.

  Every identity is checked numerically at real and complex points by the
  `tests/test_simp_sf_*.c` suites, with at least 50 cases per family.
  `MATHILDA_NO_SF_ENGINE=1` disables the pass for A/B comparison.
- **Radical denesting** — `Sqrt[A + Sqrt[B]]` and cube-root towers collapse via
  the half-sum identity when the result is cleaner.
- **Inverse trig / hyperbolic identities** — standard relations such as
  `Sin[ArcCos[x]] == Sqrt[1 - x^2]` reduce, and the complementary-angle pairs
  `ArcSin[x]+ArcCos[x]`, `ArcTan[x]+ArcCot[x]`, `ArcSec[x]+ArcCsc[x]` all fold to
  `Pi/2`.
- **Inverse-trig rational-angle combinations** — a `Z`-linear combination of
  `ArcTan`/`ArcSin`/`ArcCos` of constants plus a rational multiple of `Pi` that
  is identically zero is decided exactly: `exp(I e)` is built from the Euler
  closed forms and proven to equal `1` over the algebraic numbers (so
  `e == 0 mod 2 Pi`), with a numeric screen only selecting the `2 Pi` branch.
  Machin-type identities reduce — `4 ArcTan[1/5] - ArcTan[1/239] - Pi/4 -> 0`,
  `ArcSin[3/5] + ArcSin[5/13] - ArcSin[56/65] -> 0`. A constant factor over the
  sum is distributed first, and the rational-multiple-of-`Pi` fold applies to
  every constant sum inside the expression, not only to the whole:
  `FullSimplify[2 (ArcTan[1/2] + ArcTan[2])] = Pi`,
  `FullSimplify[3 (ArcTan[1/3] + ArcTan[3]) + 1] = 1 + 3 Pi/2`. The hyperbolic constant
  combinations (`ArcSinh`/`ArcCosh`/`ArcTanh`) reduce likewise via `e^e == 1`.
- **Conditional identities under `Assumptions`** — identities true only on a
  region/domain reduce when the assumptions establish it, via general machinery
  (never ad-hoc), with a `Reduce`/CAD entailment bridge for the sign/domain
  conditions the lightweight provers cannot settle:
  - radical-product combine `Sqrt[a] Sqrt[b] -> Sqrt[a b]` when a base is
    provably non-negative (`Simplify[Sqrt[x-1] Sqrt[x+1] - Sqrt[x^2-1], x>1] -> 0`);
  - inverse-of-forward `ArcTanh[Tanh[x]] -> x` (`x in Reals`), the hyperbolic
    analogue of `ArcTan[Tan[x]] -> x` on `-Pi/2 < x < Pi/2`; also `ArcSinh[Sinh]`,
    `ArcCsch[Csch]`, `ArcCoth[Coth]` (real argument) and `ArcCosh[Cosh[x]] -> |x|`,
    `ArcSech[Sech[x]] -> |x|` (sign from the assumptions);
  - **hyperbolic sign oracle** — the odd hyperbolics are sign-preserving, so
    `sign(Sinh[u]) = sign(Tanh[u]) = sign(Coth[u]) = sign(Csch[u]) = sign(u)` and
    `Sech[u] > 0`, feeding the principal-root / `Abs` collapse: `Sqrt[Cosh[x]^2-1]
    -> Sinh[x]` and `Sqrt[1-Sech[x]^2] -> Tanh[x]` on `x>0`, with the mirror sign
    flips on `x<0` (`Sqrt[Sinh[x]^2] -> -Sinh[x]`); and the half-angle
    `Sqrt[(Cosh[x]+1)/2] -> Cosh[x/2]`;
  - **imaginary-period phase** — the hyperbolic functions have an imaginary
    period, so `Sinh[x + 2 n Pi I] -> Sinh[x]`, `Tanh[x + n Pi I] -> Tanh[x]`,
    `Cosh[n Pi I] -> (-1)^n` for a symbolic integer `n` (a real multiple of `Pi`
    is correctly *not* a period). These, with the complex-component and
    inverse-hyperbolic cases above, form the assumed-hyperbolic stress corpus
    (`tests/test_hyp_assume_simplify.c`), the sibling of the assumed-trig corpus.
  - `Abs[z]^2` / `Re` / `Im` via `ComplexExpand` when the variables are real;
  - inverse-function **addition** identities on a region, e.g.
    `ArcTan[x]+ArcTan[y]-ArcTan[(x+y)/(1-x y)] -> 0` on `-1<x<1 && -1<y<1`, and the
    `ArcTanh`/`ArcSinh`/`ArcCosh` analogues — decided by a derivative-constancy
    engine (gradient `== 0`, branch-cut-free on the connected region by `Reduce`,
    value `0` at a sample point) or a pointwise forward-function recognizer.
    These are sound: nothing reduces without the region established (a wrong or
    too-large region, e.g. crossing `x y = 1`, is left unchanged).
- **Logarithm simplification** — `Log` of a positive rational is decomposed over
  its prime factors, and linear combinations of logs are fused
  (`Sum c_i Log[a_i] -> Log[Prod a_i^c_i]`).
- **Log-power symmetry under positivity** — `base^exp -> Exp[exp Log[base]]`
  when the base and every single-arg `Log` argument in the exponent are provably
  positive, exposing the symmetry `x^Log[y] = y^Log[x]` so it cancels
  (`Simplify[x^Log[y] - y^Log[x], x>0 && y>0] -> 0`). Kept only on a strict
  complexity win, so a standalone `x^Log[x]` is left unchanged; the two-sided
  positivity gate is required — a one-sided assumption (only `y>0`) correctly
  does **not** reduce, since the identity fails at `x<=0`.
- **Constant complex powers** — a variable-free `Power[c1, c2]` whose base is not
  a positive real folds to its principal value `Exp[c2 Log[c1]]`:
  `Simplify[I^I - E^(-Pi/2)] -> 0`, `Simplify[(-1)^I E^Pi] -> 1`. Taken only on a
  whole-expression complexity win, so `2^I`, standalone `I^I`, and surds such as
  `(-1)^(1/3)` are preserved.
- **Inverse-function logarithmic forms** — `ArcCos` joins `ArcSin`/`ArcSinh`/
  `ArcTanh` in the `TrigToExp`/`ExpToTrig` table, so
  `Log[x + I Sqrt[1-x^2]] = I ArcCos[x]` is recognised (principal-value general,
  unconditional). `ArcCosh[u] = Log[u + Sqrt[u^2-1]]` is recognised **under
  `u >= 1`** — the combined radical is branch-correct only there, so the gate is
  mandatory (it is left unreduced for `u <= -1`).
- **Range-gated inverse-of-direct trig** — `ArcSin[Sin[x]] -> x` on
  `-Pi/2 <= x <= Pi/2`, `ArcCos[Cos[x]] -> x` on `0 <= x <= Pi`,
  `ArcCot[Cot[x]] -> x` on `0 < x < Pi` (each inverse is a bijection from exactly
  that strip; mirrors the existing `ArcTan[Tan[x]]`). Off-range inputs are left
  unchanged.
- **Root-of-unity powers under integer assumptions** — a root of unity raised to
  an integer-valued exponent is reduced modulo the base's order. The exponent is
  reduced by a Boolean-ring mod-2 reduction (`F2[g]/(g^2-g)`: coefficients mod 2,
  `g^e -> g`, like-monomials XOR — sound because `g^e == g (mod 2)` for integer
  `g`), with `I = (-1)^(1/2)`, `-I = (-1)^(-1/2)` and `E^(I Pi X) = (-1)^X` routed
  to the same engine. So for integer `n, m`: `(-1)^(2n+1) -> -1`, `(-1)^(3n) ->
  (-1)^n`, `(-1)^(n^2) -> (-1)^n`, `(-1)^(n(n+1)) -> 1`, `I^(4n) -> 1`,
  `I^(2n) -> (-1)^n`, `(-I)^(2n) -> (-1)^n`, `(-1)^Mod[n,2] -> (-1)^n`, and
  `(-1)^(n-m) -> (-1)^(n+m)`. It declines (leaves the power unevaluated) on any
  exponent it cannot express as a polynomial in provably-integer generators, and
  off the integer assumption (e.g. `(-1)^(2n)` does **not** fold for real `n`).
- **Pi-periodicity with a compound integer coefficient** — `Sin[K Pi] -> 0`,
  `Cos[K Pi] -> (-1)^K`, and the shift `Sin[t + K Pi] -> (-1)^K Sin[t]` fire for
  any provably-integer `K` (not only a bare symbol), so e.g.
  `Sin[(n+m) Pi] -> 0` and `Cos[(n+m) Pi] - (-1)^(n+m) -> 0`. A factored
  coefficient that is not itself an integer is split into its integer part and
  a residual (v0.6142): `Cos[(n - 1/2) Pi] -> 0`, `Sin[(2n+1) Pi/2] -> (-1)^n`,
  `Sin[(n + 1/3) Pi] -> (-1)^n Sqrt[3]/2`, `Sin[(n + x) Pi] -> (-1)^n Sin[Pi x]`;
  `(n/2 + 1/2) Pi`, with no integer term, is left alone. The emitted
  `(-1)^K` is then canonicalised by the root-of-unity reducer above. Also
  `E^(2 I Pi n + z) -> E^z` and `E^(I Pi n + z) -> (-1)^n E^z`.
- **Symbolic GCD/LCM and orthogonal-polynomial values under integer
  assumptions** — for integer `a, b, n`: `GCD[a,a] = Abs[a]`, `GCD[a,1] = 1`,
  `LCM[a,1] = Abs[a]`, `GCD[a,b] = 1` when `|a-b| = 1` (so `GCD[n,n+1] = 1`), and
  `LegendreP[n,-1] = (-1)^n` (`LegendreP[n,1] = 1` is unconditional). The core
  GCD/LCM evaluators are unchanged, so these fire only under the assumption.
- **Gamma / factorial / combinatorics ratios under integer assumptions** — the
  Factorial-ratio engine first converts `Gamma[z] -> Factorial[z-1]`,
  `Pochhammer[a,m] -> Factorial[a+m-1]/Factorial[a-1]`, and
  `Binomial[p,q] -> Factorial[p]/(Factorial[q] Factorial[p-q])` (restoring the
  Gamma form on output), so for integer `n, k`: `Gamma[n+1] = n!`,
  `Gamma[n+2]/Gamma[n] = n(n+1)`, `Binomial[n,k] = Binomial[n,n-k]`, Pascal's
  rule, `Pochhammer[1,n] = n!`, and `Factorial2[2n] = 2^n n!`. The conversion is
  gated on an active integer-assumption context so unassumed `Simplify` and the
  Sum engine are unaffected.
- **Rounding and modular reductions under integer assumptions** — for integer
  `n`: `Floor[n] -> n`, `Ceiling[n] -> n`, `Round[n] -> n`,
  `FractionalPart[n] -> 0`, `Mod[n, 1] -> 0`; integer-shift extraction
  `Floor[n + x] -> n + Floor[x]` (and `Ceiling`/`Round`/`FractionalPart`);
  floor-division `Floor[P/d] -> (P - Mod[P,d])/d` so
  `Floor[n/2] + Ceiling[n/2] -> n`; divisibility `Mod[n m, m] -> 0`; and
  parity-preserving `Mod[n^2, 2] -> Mod[n, 2]`. Each declines off the integer
  assumption (`Floor[n]` and `Mod[n,1]` are left alone for real `n`).
- **Branch-gated power of an exponential** — `(E^w)^r -> E^(r w)` when `Im[w]` is
  provably in `(-Pi, Pi]` (so the principal `Log` recovers `w`), e.g.
  `Sqrt[E^(2 I x)] -> E^(I x)` under `-Pi/2 < x < Pi/2`. This is the sound,
  assumption-gated counterpart of `PowerExpand`'s unconditional collapse, so it
  does **not** reduce off the strip.
- **Pythagorean completion and reduction** for trig and hyperbolic squares.
- **Exact trig/exp zero-recognition** — a `Plus` that is a rational function of a
  single exponential kernel `t = E^(I x)` and is identically zero (canonically a
  Risch antiderivative diff-back `D[G] - f`) is proven `0` by exact rational
  point-evaluation on a Nullstellensatz grid — no numeric sampling, no slow
  `Together`. When that rigorous test declines — because of bare polynomial
  dependence on the kernel variable (e.g. the `x` in the `x E^x Sin[x]`
  diff-back) or mixed real+imaginary exponential kernels
  (`E^((1+I) x) = E^x E^(I x)`) — an exact `TrigToExp`-collapse fallback catches
  the identity: `Simplify[D[Integrate[x E^x Sin[x], x], x] - x E^x Sin[x]] -> 0`,
  and angle-addition identities such as
  `Sin[x] Cos[y] + Cos[x] Sin[y] - Sin[x + y] -> 0` collapse too. A circular trig
  head with an affine argument `k x + c Pi` (`c` rational) is handled by
  expanding the constant phase out of the kernel (the `c Pi` part contributes
  exact root-of-unity coefficients), so `Tan[Pi/2 - x] - Cot[x] -> 0`,
  `Tan[x] + Tan[x + Pi/3] + Tan[x + 2 Pi/3] - 3 Tan[3 x] -> 0`, and
  `Sin[x] Sin[Pi/3 - x] Sin[Pi/3 + x] - 1/4 Sin[3 x] -> 0` (and `PossibleZeroQ`
  agrees). The same applies to a hyperbolic head with an affine *imaginary*
  phase `k x + i c Pi` (`Cosh[i c Pi] = Cos[c Pi]`, `Sinh[i c Pi] = i Sin[c Pi]`
  fold to the same root-of-unity coefficients), so `Tanh[x + I Pi] - Tanh[x]
  -> 0`, `Tanh[I Pi/2 - x] + Coth[x] -> 0`, and `Tanh[x] + Tanh[x + I Pi/3] +
  Tanh[x + 2 I Pi/3] - 3 Tanh[3 x] -> 0`.
- **Trig / radical-trig rational normal form** — rational functions of trig and
  hyperbolic kernels are reduced to a canonical fraction modulo the Pythagorean
  ideal. A quadratic radical of a kernel (e.g. `Sqrt[Tan[x]]`, `Tan[x]^(3/2)`) is
  carried as an algebraic generator `l` with `l^2 = g`, so rational functions of
  `Sqrt[Tan[x]]` reduce too — `Simplify[Tan[x]/Sqrt[Tan[x]]] -> Sqrt[Tan[x]]`,
  and `D[Integrate[Sqrt[Tan[x]], x], x] // Simplify -> Sqrt[Tan[x]]`. Radicands
  that are rational with an *odd* generator in the denominator (`Cot = Cos/Sin`,
  `Csc = 1/Sin`) are handled too: the inverse odd-generator powers the relation
  injects are cleared before the denominator is rationalised, so
  `Simplify[Cot[x]/Sqrt[Cot[x]]] -> Sqrt[Cot[x]]`.
- **Radical function-field normal form** (radical function-field work,
  `nfrat_radical_normal_form` in `src/poly/nfrat.c`, called first by
  `simp_algebraic_field`). An expression rational in variables `x1..xm`, in
  constant algebraic numbers and in radicals `B^(p/q)` of non-constant radicands
  `B` in `K(x)` is an element of `L = K(x)[h_1..h_r]/(h_i^Q_i - R_i)`, `K` the
  number field of the constants (`Q` when there is none):
  - *the tower*: one generator per radicand class, a class being a radicand up
    to a positive rational factor (`(2 x)^(1/3) = 2^(1/3) x^(1/3)` holds for
    principal values, since `arg(2 x) = arg(x)`). `Q_i` is the lcm of the
    class's indices, and `B^(p/q) = g^(p Q/q)` with `g = B^(1/Q)`: an integer
    power of one principal radical is always exact, so
    `(8 + x^3)^(5/3) = (8 + x^3) g^2`. A rational radicand `N/D` is rescaled to
    the integral `h = D g`, `h^Q = N D^(Q - 1)` (every generator's variable is
    fixed before any `R` is built; until v0.6962 a later generator aliased the
    first variable and `Sqrt[1 + 1/x^2]` beside `Sqrt[1 + x^2]` got `R = 0`, so
    `Simplify[(2 + 3/x^4)^(5/4) - (3 + 2 x^4)^(5/4)/x^5]` was `0`, false
    outside `|Arg[x]| < Pi/4`). A bare-symbol radicand `s` is
    eliminated, `s = t^Q` with `t` transcendental (exact on every branch, no
    dimension). No other identification is made: `Sqrt[a] Sqrt[b] -> Sqrt[a b]`
    and `(-B)^(1/2) -> I B^(1/2)` fail on part of the plane, so dependent
    radicands keep separate generators.
  - *arithmetic*: an element is `A / P_1^e_1 .. P_s^e_s`, `A` reduced modulo the
    relations and the `P_j` generator-free monic polynomials over `K`.
    Denominators are rationalised by the norm: per generator, the traces
    `Tr(A^k) = Q [h^0] A^k` give the characteristic polynomial of
    multiplication by `A` (Newton's identities), and Cayley-Hamilton gives
    `A adj = Norm(A)`. The identity holds in any commutative ring, so the
    rewrite is exact; a zero norm (a zero divisor, `(x^2)^(1/2) - x`) declines.
    The content is cancelled over `K` with certified gcds.
  - *canonical form and zero test*: the form is canonical when `L` is a field,
    which Kummer theory decides (each radicand has a squarefree factor, of
    multiplicity prime to its index, coprime to every other radicand). A zero
    normal form is a proof of zero in every case.
  - *read-back*: `Sum c_m(x) y^m`, each `c_m` factored over `K` and written in
    the caller's own constant radicals, with a radicand factor absorbed into its
    radical when that shortens the term
    (`c y^2/(8 + x^3) = c (8 + x^3)^(-1/3)`). The sum, the sum over one
    denominator and the dual `1/nf(1/nf)` are scored, and the lowest is kept
    when it beats the input; the generator engine below is the fallback
    (nested radicals, transcendental atoms).

  The reported `D[Integrate`GeneralisedGoursat[(x - 1 - Sqrt[3] I)/((x + 1 +
  Sqrt[3] I) (x^3 + 8)^(1/3)), x], x]` (902 leaves, constants `(-1)^(1/3)`,
  `2^(1/3)`, `(-2)^(1/3)`, `(-1/2)^(1/3)`, `Sqrt[3]`) took 3.3 s (7.4 s on a
  loaded machine) and returned about 15 unsimplified fractions; `Simplify` now
  gives `(-2 (-1)^(1/3) + x)/((2 (-1)^(1/3) + x) (8 + x^3)^(1/3))`, the integrand
  (`2 (-1)^(1/3) = 1 + I Sqrt[3]`), in 0.15 s. Branch traps stay as they are:
  `Simplify[Sqrt[x] Sqrt[1 + x] - Sqrt[x + x^2]]`, `Simplify[Sqrt[-x] - I Sqrt[x]]`,
  `Simplify[(x^3)^(1/3) - x]` and `Simplify[(-8 - x^3)^(1/3) + (8 + x^3)^(1/3)]`
  are unchanged. Caps: dimension 64 (eliminated radicands free), 6 classes,
  16 variables, the nfrat term budget, and an a-priori bound on `[K:Q]` (read
  off the prime factors of rational radicands, the root-of-unity orders and the
  index of each nested radical; at most 32 for the rational part), because the
  primitive element of a degree-54 field takes ~25 s to build. When the field
  takes an input of more than 1000 leaves the generator engine is skipped, and
  on a result of more than 150 leaves neither the re-dispatch polish nor
  `simp_dispatch`'s second pass over a kernel-free result runs: they work in
  the same field and never improved the form there, and on an 89k-leaf Trager
  derivative they were whole Simplify searches on every sub-node (3 s).

  On a 146-case sample of benchmark 265 (`Simplify[D[F, x]]`, `F` the
  `GeneralisedGoursat` answer) the integrand or a form no larger comes back in
  134 cases, against 105 before; total time 1148 s -> 230 s. On 118 `Trager`
  answers, 96 against 89. No case got worse. The misses are `RootSum` answers
  (not a radical field), two forms one and three leaves larger, the
  degree-54 field, and timeouts in both binaries.
- **Algebraic-function-field canonical form** (v0.6117, `simp_algebraic_field`
  in `src/simp/radrat.c`) — a rational function of radicals with a symbolic radicand
  gets the `RootReduce` canonical form over the field its radicals generate (any
  number of radicals, parameters and nesting levels; see `RootReduce` in
  `algebra.md`). The denominator is rationalised by one linear solve over
  `Q(params)`, and radicand factors are absorbed back into the radicals. The pass
  runs as a top-level fast path, before the per-subnode descent, and in
  `simp_dispatch`. Its result is adopted only when the score strictly improves, and
  it is then polished by the assumption-aware bottom-up pass. It returns a
  re-differentiated algebraic antiderivative to its integrand in milliseconds:
  `Simplify[D[Integrate[1/(x^4 + 1)^(1/4), x, Method -> "Trager"], x]] ->
  1/(1 + x^4)^(1/4)` (3 ms; was left as an unreduced quotient), and
  `Simplify[D[Integrate[x^(4/3)/(a Sqrt[x] + b)^(2/3), x], x]] ->
  x^(4/3)/(b + a Sqrt[x])^(2/3)` (5 ms; was unreduced). Algebraic dimension is
  capped at 64 and input size at 20000 leaves.
  **Transcendental atoms** (v0.6585). Simplify's call builds the field over
  `Q(params, T_1..T_k)(radicals)`. Each atom `T_i` the algebra cannot see into is
  a free parameter:
  - a kernel (`Log[x]`, `f[x]`, `BesselJ[0, x]`);
  - a power with a symbolic exponent, split into integer powers of one generator.
    `E^(3x)` and `E^(6x)` become `g^3` and `g^6` with `g = E^x`, and
    `E^(-I x)` becomes `(E^(I x))^-1`. A radical of a generator reads back as
    that radical: `Sqrt[g]` is `Sqrt[E^x]`, never `E^(x/2)`, since
    `(E^z)^(p/q) = E^(p z/q)` holds only for `-Pi < Im[z] <= Pi` (v0.6962;
    `Simplify[Sqrt[E^x] - E^(x/2)]` was `0`). Rational coefficients of one
    exponent monomial share one generator `b^(m/L)`, `L` the lcm of their
    denominators, after a numeric coefficient is distributed over a sum:
    `E^x`, `E^(x/2)` and `E^((1 + x)/2)` are `g^2`, `g` and `E^(1/2) g` with
    `g = E^(x/2)` (v0.6962). Before, `E^(x/2)` and `E^((1 + x)/2)` were
    generators independent of `E^x`, and the dual form of
    `Sqrt[E^(1 + x)] + E^((1 + x)/2)` divided by the hidden zero
    `E g1 - g0^2`, so Simplify returned `0`. Generators that still share a
    monomial (an `I`-rational or irrational coefficient) make the layer
    decline.

  The layer runs only when a radicand outside the kernels holds an atom
  (`Sqrt[a + E^(3x)]`, `Sqrt[a + Log[x]]`). An atom next to radicals with plain
  radicands (`U Erf[..]/(Sqrt[1/nu] Sqrt[nu])`) leaves the engine declining as
  before, so the general search, which the fast path would otherwise pre-empt,
  keeps those inputs. The layer has its own budget: dimension ≤ 8 and ≤ 6
  parameters. Once it runs, the imaginary unit enters as the root of unity `omega`
  (`omega^2 + 1 = 0`), ordered below every radical. This is sound: an identity in independent
  indeterminates survives substituting each atom's value. A numeric-constant
  kernel (`Root[..]`, `Sin[Pi/7]`) is not generic, so it declines. When the input
  has circular or hyperbolic heads, Simplify also reduces `TrigToExp[input]`, reads
  it back with `ExpToTrig`, and keeps the lower-scoring form. Trig atoms are
  related (`Sin^2 + Cos^2 = 1`), and over `E^(I x)` the field sees that relation.
  Examples:
  - `Simplify[D[Integrate[1/Sqrt[E^(3x) + a], x, Method -> "Bronstein"], x]] ->
    1/Sqrt[a + E^(3 x)]` (was `-1/Sqrt[a] - E^(3 x)/(a Sqrt[a + E^(3 x)] -
    Sqrt[a] (a + E^(3 x)))`);
  - `... Cos[x]/Sqrt[3 + Sin[x]] ... -> Cos[x]/Sqrt[3 + Sin[x]]`;
  - `... 1/(x Log[x] Sqrt[a + Log[x]]) ...` round-trips.

  RootReduce and the Together/Cancel zero test keep the plain field. The
  out-of-sample sweep `tools/simplify_atoms/gen.m` covers 300 random integrands
  in 15 families, 3 seeds and the Bronstein and Automatic methods. 285 are
  decided, all recovered: 279 as the integrand itself, and 6 with the numeric
  content of a radicand pulled out (`Sqrt[4 + y]/Sqrt[2]` for `Sqrt[2 + y/2]`).
- **Square-root generator reduction** (`simp_algebraic`): up to four distinct
  `Sqrt` bases become generators `g_i` with `g_i^2 = u_i`, the expression is
  reduced over `Q(vars)[g_1, ..., g_n]` and its denominator rationalised by
  conjugation. The pass engages only when every surd sits in a polynomial
  position -- reached through `Plus`, `Times` and the base of an integer or
  half-integer power. A surd inside an exponent, a function argument or the base
  of a symbolic power (`x^((1 + Sqrt[5])/2)`, `Log[Sqrt[x]]`,
  `(1 + Sqrt[x])^a`) is outside its ring, and the input is left to the other
  transforms (before, `Simplify[(Sqrt[x] + 1)^a/(Sqrt[x] - 1)]` printed
  `CoefficientList::poly` naming the internal generator, and `Check[]` took its
  failure branch).
- **Multi-generator radical rational normal form** — a rational function of two
  or more distinct radical bases (e.g. `a^(1/3)` and `(a+b x)^(1/3)`) is reduced
  in the quotient ring `K[g_1, ..., g_n] / <g_k^{q_k} - base_k>`: each base is
  carried as an algebraic generator, the terms are combined over a common
  denominator, reduced modulo the generator relations, and the denominator is
  rationalised, before the radicals are substituted back. This recovers cross-base
  cancellations the single-generator `Together`/`Cancel` path cannot — e.g.
  `D[Integrate[1/(x^3 (a+b x)^(1/3)), x], x] // Simplify -> 1/(x^3 (a+b x)^(1/3))`.
  **Algebraic *constant* radicals** such as `Sqrt[2]` are collected as generators
  too (with the relation `s^q - c`, e.g. `s^2 - 2`), so a rational function of `x`,
  one `x`-dependent radical, and a constant radical in its coefficients — the shape
  of an antiderivative re-differentiated against its integrand — reduces too:
  `D[Integrate[(x^2+1)/(x^3 Sqrt[2x^4-2x^2+1]), x], x] - integrand // Simplify ->
  0` (previously this fell into the algebraic-field `Together` over
  `Q(x)[R]/(R^2-q)` and did not terminate). The pass engages only when at least
  one base carries a free symbol — a purely numeric radical identity is left to the
  `RootReduce`/qqbar pass — and the result is adopted only when its `SimplifyCount`
  strictly improves, so it never regresses a case.
- **Equation / inequality rebalancing** — a binary relation is normalised by
  dividing through the GCD of integer coefficients and partitioning terms across
  the relation; the rebalanced form is kept when its `SimplifyCount` is lower.
  Strict inequalities flip when divided by a negative.

```mathematica
In[1]:= Simplify[Sqrt[2] Sqrt[3]]
Out[1]= Sqrt[6]

In[2]:= Simplify[Sqrt[6] - Sqrt[2] Sqrt[3]]
Out[2]= 0

In[3]:= Simplify[1 - (-1)^(1/3) + (-1)^(2/3)]
Out[3]= 0

In[4]:= Simplify[1 - (-1)^(1/5) + (-1)^(2/5) - (-1)^(3/5) + (-1)^(4/5)]
Out[4]= 0

In[5]:= Simplify[Sqrt[3 + 2 Sqrt[2]] - (1 + Sqrt[2])]
Out[5]= 0

In[6]:= Simplify[Sin[ArcCos[x]] - Sqrt[1 - x^2]]
Out[6]= 0

In[7]:= Simplify[ArcSin[x] + ArcCos[x] - Pi/2]
Out[7]= 0

In[8]:= Simplify[Log[72] - 3 Log[2] - 2 Log[3]]
Out[8]= 0

In[9]:= Simplify[4 Sin[x]^2 Cos[x]^2 + 4 Sin[x] Cos[x] + 1]
Out[9]= (Cos[x] + Sin[x])^4

In[10]:= Simplify[2 x - 4 y + 6 z - 10 == -8]
Out[10]= x + 3 z == 1 + 2 y

In[11]:= Simplify[-2 x < 4]
Out[11]= x > -2
```

### Assumptions

`Simplify[expr, assum]` simplifies under `assum`, which may be equations,
inequalities, domain specifications such as `Element[x, Integers]`, or logical
combinations of these. A list `{a1, a2, ...}` is treated as the conjunction
`And[a1, a2, ...]`. Under provable positivity / reality, `Simplify` applies
`Log`/`Power` identities — `Log[a b] -> Log[a] + Log[b]`, `(a b)^c -> a^c b^c`,
`(a^p)^q -> a^(p q)`, `Log[a^p] -> p Log[a]` and the like — whenever the
operand-domain conditions follow from the assumption set. The reverse
direction, fusing `Sum[c_i Log[a_i]]` into one `Log`, needs every `a_i > 0`
and either integer ratios `c_i/c_1` (fused as `c_1 Log[Product[a_i^(c_i/c_1)]]`)
or every `c_i` real. A positivity that the reduction-based entailment or
`Refine` derives counts only when every variable of `a_i` is known to be real,
since both read `a > 0` with real variables. So `Log[2 + x^2] + Log[3 + x^2]`
and `x Log[2] + x^2 Log[3]` are left alone with no assumptions (each fusion
is off by `2 Pi I` at `x = 1 + 2 I`), and are fused under
`Element[x, Reals]`. Per-symbol sign facts
drive `Sqrt[x^2] -> x` / `-x` / `Abs[x]`, and integer facts drive the
`Sin[n Pi] -> 0`, `Cos[n Pi] -> (-1)^n` family.

**Radicals of sums under assumptions (v0.6963).**
- **When it applies:** a power `b^e` whose base is a sum, with `e` not provably an
  integer. Often the sum is a quotient in disguise, `1 + 1/x^2 = (1 + x^2)/x^2`.
- **The rewrite:** the base is brought to its factored rational normal form
  (`Together`, then `FactorList` over Q), `b = c Π f_i^(k_i)`. Every factor provably
  positive under the assumptions splits out as `f_i^(k_i e)`, and the rest stays
  together inside one power.
- **Soundness:** for `P > 0`, `(P R)^e = P^e R^e` on the principal branch for any
  `R` and `e`.
- **Even powers:** a real factor to an even power splits as `|f|^(k e)`. So
  `(x^6)^(1/3) → x^2` and `Sqrt[x^2 + 2 x y + y^2] → Abs[x + y]` for real `x, y`.
- **Examples:** `Simplify[(1 + 1/x^2)^(3/2) - (1 + x^2)^(3/2)/x^3, x > 0]` and
  `Simplify[Sqrt[(x - 1)/(x^2 - 1)] - 1/Sqrt[x + 1], x > 1]` are 0.
- **When the factors are not provably positive:** they are left inside one power.
  `Sqrt[(x - 2) (x - 3)]` is not split for `x > 0`, where both factors can be
  negative.
- **Cost:** one `Together` and one `FactorList`, only under assumptions and only
  for a sum or even-power base.

A **deep sign oracle** extends `Abs[g] -> ±g` and `Sqrt[g^2] -> ±g` to an
*arbitrary* real `g` whose sign is fixed on the assumed region — not just bare
symbols. It layers the structural provers, a decomposition of the pole-bearing
trig family (`sign[Tan] = sign[Sin] sign[Cos]`, `sign[Sec] = sign[Cos]`, …), and
a sound Reduce/CAD base case (a sign is proved only when the opposite strict
inequality is unsatisfiable on the region). It declines — leaving `Abs`/`Sqrt`
intact — wherever the sign is not constant (e.g. `Abs[Cos[x]]` on `0 < x < Pi`,
which flips at `Pi/2`, or an unbounded region).

```mathematica
In[1]:= Simplify[Abs[Sin[x]], 0 < x < Pi/2]
Out[1]= Sin[x]

In[2]:= Simplify[Abs[Tan[x]] + Tan[x], Pi/2 < x < Pi]
Out[2]= 0
```

When no positional assumption and no `Assumptions` option are given, `Simplify`
reads the current value of `$Assumptions`.

```mathematica
In[1]:= Simplify[Sqrt[x^2], x > 0]
Out[1]= x

In[2]:= Simplify[Sqrt[x^2], Element[x, Reals]]
Out[2]= Abs[x]

In[3]:= Simplify[Log[a b], a > 0 && b > 0]
Out[3]= Log[a] + Log[b]

In[4]:= Simplify[(a^p)^q, a > 0 && Element[p, Reals]]
Out[4]= a^(p q)

In[5]:= Simplify[Sqrt[x^2 y^2], x > 0 && y < 0]
Out[5]= -x y

In[6]:= Simplify[Cos[k Pi], Element[k, Integers]]
Out[6]= (-1)^k

In[7]:= Simplify[Log[E^(x + y)], {Element[x, Reals], Element[y, Reals]}]
Out[7]= x + y
```

A predicate that appears literally among the assumed facts folds to `True`:

```mathematica
In[8]:= Simplify[x > 0, x > 0]
Out[8]= True
```

### Options

- **`Assumptions`** (default `$Assumptions`) — the facts assumed while
  simplifying. An explicit `Assumptions -> X` overrides `$Assumptions`; a
  positional assumption is conjoined with `$Assumptions`.
- **`ComplexityFunction`** (default the built-in `SimplifyCount` measure) — ranks
  candidate forms; `Simplify` returns the lowest-scoring one. A custom function
  `f` must return an integer or bigint for `f[candidate]`; otherwise the default
  is used. `ComplexityFunction -> Automatic` is a synonym for the default and
  takes the fast native scoring path. Compared with the default, `LeafCount`
  drops the integer-digit penalty.
- **`TransformationFunctions`** (default `Automatic`) — the functions applied to
  try to transform parts of `expr` (see [TransformationFunctions](#transformationfunctions)).
- **`TimeConstraint`** (default `Infinity`) — a budget in seconds of **CPU time**
  (process CPU, `mth_cpu_seconds`), not elapsed time: it bounds how much of the
  search is tried, so it decides which form comes back, and an elapsed-time budget
  stopped the search earlier on a busy machine.
  A scalar `t` bounds the **whole call**: the budget is honoured on every path —
  the heuristic search, the specialised rational/polynomial/log-exp pipelines
  (including the SHAPE_RATIONAL input that dispatches straight to a pipeline),
  the bottom-up descent, and the seed phase — so the entire `Simplify[expr, …]`
  returns the best form found so far once `t` is exhausted. A list
  `{tLoc, tTot}` additionally caps each individual sub-expression's search at
  `tLoc` while the whole call is capped at `tTot` (matching `FullSimplify`); a
  one-element `{tLoc}` sets the per-sub-expression budget only. The check is
  synchronous between search steps, so it fails gracefully with no memory leak,
  but it does **not** interrupt a single long-running kernel call mid-flight (a
  pathological single `Together`/`Factor` is instead bounded by the poly engine's
  own degree/size guards). `Infinity` (the default) imposes no limit.

```mathematica
In[1]:= Simplify[1/(x - 1) + 1/(1 - x), TransformationFunctions -> {Together}]
Out[1]= 0

In[2]:= Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {Together}]
Out[2]= Cos[x]^2 + Sin[x]^2

In[3]:= Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {Automatic, Together}]
Out[3]= 1

In[4]:= Simplify[a + b, TransformationFunctions -> {(# /. a -> 0 &)}]
Out[4]= b
```

**Inverse-trig folding to rational multiples of π (v0.6491).** A sum of
ArcTan/ArcSin/ArcCos/ArcCot terms whose value is (p/q)π, with q ≤ 360, folds to
that value only when the inverse-function decider proves the difference zero:
`Simplify[4 ArcTan[1/5] - ArcTan[1/239]] = Pi/4`.

**Kummer-field denesting and Root objects (v0.6493).**
- A pure radical constant with a nested radical r^(1/n) is denested when
  r^(1/n) = c^(1/n) u with c rational and u in the Kummer field of r's
  radicals. The candidate is found by lattice reduction and proved exactly:
  `Simplify[(2^(1/3) - 1)^(1/3)] = (3^(1/3) - 6^(1/3) + 12^(1/3))/3`.
- A Root of a composed binomial or quadratic q(x^m) is given in radicals.

**Wave 5 (2026-11).** An And/Or of real comparisons in one variable with exact polynomial sides is decided by the univariate real solver: `Simplify[x < 2 && x > 3]` is `False`, `Simplify[x > 3 && x > 2]` is `x > 3`. `Max`/`Min` are refined under the assumptions (`Simplify[Max[x, y], x > y]` is `x`). Wrong argument counts give `Simplify::argt` / `::nonopt`.

**Relations merged under assumptions and per variable (2026-12-29).** The
merge also runs when assumptions are given, and on an And/Or that mentions
several variables it merges each variable's operands separately:
`Simplify[1 < t && 2 < t, t > 0]` is `t > 2`, and
`Simplify[x > 1 && y > 0 && x > 2 && y > 3]` is `x > 2 && y > 3`. Operands
that couple variables (`x + y > 0`) are kept as they are. Each merge is an
equivalence over the Reals, so it holds under any assumptions. With
assumptions, Simplify also simplifies the unmerged form relation by relation
and returns the smaller of the two: `Simplify[t > -1 && t < 5, t > 0]` is
`t < 5`, not the merged `-1 < t < 5`.

## FullSimplify
Tries a wider range of transformations than `Simplify`, drawing on a library of
known elementary- and special-function identities, and returns the simplest form
it finds.

- `FullSimplify[expr]` — simplify using the relevant function identities.
- `FullSimplify[expr, assum]` — simplify under the assumptions `assum`.

`FullSimplify` is a wrapper around `Simplify`: it scans `expr` for the function
heads it contains, gathers the transformation functions registered for those
heads, and feeds them to `Simplify` via `TransformationFunctions ->
{Automatic, ...}`. Because `Simplify` only ever keeps a candidate of strictly
lower complexity, **`FullSimplify` always yields at least as simple a form as
`Simplify`** but may take longer.

When a transformation function improves the form, `Simplify` runs its built-in
pipeline once more on the transformed form (the same call without
`TransformationFunctions`) and keeps that when strictly simpler, so what a
transformation exposes is simplified too. The gamma library includes the
`FunctionExpand` value of a polygamma at a rational point (Gauss's digamma
theorem, the zeta forms of higher orders), so
`FullSimplify[EulerGamma + PolyGamma[0, 3/2] - (2 - 2 Log[2])]` is `0` (the
transform leaves `2 Log[2] - Log[4]`, which the rerun zeroes), while a lone
`PolyGamma[0, 3/2]` stays, being the simpler form.

Identities are organised into per-function-family libraries that are loaded
**only when a matching head appears** in the input, so a request involving no
special functions costs no more than `Simplify`, and the collection scales to
many identities without slowing the common case. The first-cut libraries cover
the gamma family (`Gamma`/`LogGamma`/`PolyGamma` recurrences,
`Pochhammer`/`Beta`/`Factorial` → `Gamma`, plus guarded **pair** reductions:
reflection `Gamma[z] Gamma[1-z] -> Pi/Sin[Pi z]` for non-integer `z`, its
symmetric form `Gamma[1/2+d] Gamma[1/2-d] -> Pi/Cos[Pi d]`, and the shifted form
`Gamma[1+d] Gamma[1-d] -> Pi d/Sin[Pi d]`, all valid for every complex `d` — so
`FullSimplify[Gamma[1/4] Gamma[3/4]] -> Pi Sqrt[2]`,
`FullSimplify[Gamma[1+I] Gamma[1-I]] -> Pi Csch[Pi]`, and
`FullSimplify[Gamma[1/2 + I b] Gamma[1/2 - I b]] -> Pi Sech[Pi b]` for symbolic
(complex) `b`), the error
functions
(`Erf[z] + Erfc[z] -> 1`), the dilogarithm (`PolyLog[2, z] + PolyLog[2, -z] ->
PolyLog[2, z^2]/2`), real radicals (`Surd[x, n]^n -> x`), and the
**logarithm of a trig/hyperbolic cofunction combination** — the real-log
antiderivative (Gudermannian) family, which has no general algorithmic route and
so lives here rather than in `Simplify`:
`Log[Sec[x] ± Tan[x]] -> ± ArcTanh[Sin[x]]`,
`Log[Csc[x] ± Cot[x]] -> ± ArcTanh[Cos[x]]`,
`Log[Cosh[x] ± Sinh[x]] -> ± x`,
`Log[Coth[x] ± Csch[x]] -> ± ArcCoth[Cosh[x]]`, and the half-angle forms
`Log[Tan[x/2]] -> -ArcTanh[Cos[x]]`, `Log[Cot[x/2]] -> ArcTanh[Cos[x]]`,
`Log[Tanh[x/2]] -> -ArcCoth[Cosh[x]]`, `Log[Coth[x/2]] -> ArcCoth[Cosh[x]]`. Each
two-term rule is coefficient-tolerant for a provably-positive factor at either
sign (`Log[2 Sec[x] - 2 Tan[x]] -> Log[2] - ArcTanh[Sin[x]]`), matching whichever
factored or distributed form the pipeline produces; a symbolic or negative
coefficient, or an unequal pair, is left untouched (no branch is crossed).

**Gamma-family relation tables** (issue #284, v0.7494). `Simplify` and
`FullSimplify` carry two tables for the Gamma family. Both are derived in
[`docs/design/simp_special_functions.md`](../../design/simp_special_functions.md),
§3.5–3.9.

- **Conditional table** (`src/simp/simp_sf_gamma_cond.c`). Each row is an
  evaluation that holds only where its condition holds, and it fires only when
  the assumptions **prove** that condition. Arguments may be compound and the
  condition may be stated on `Re`:
  - `Gamma[a, 0] → Gamma[a]` and `GammaRegularized[a, 0] → 1`, for Re a > 0;
  - `GammaRegularized[a, 0, z] → 1 − GammaRegularized[a, z]`, for Re a > 0;
  - `BetaRegularized[0, a, b] → 0` (Re a > 0) and `BetaRegularized[1, a, b] → 1` (Re b > 0);
  - `Log[Gamma[x]] → LogGamma[x]`, for x > 0;
  - `InverseGammaRegularized[a, GammaRegularized[a, z]] → z`, for a, z > 0;
  - `InverseBetaRegularized[BetaRegularized[z, a, b], a, b] → z`, for 0 < z < 1 and a, b > 0;
  - the right inverses (`GammaRegularized[a, InverseGammaRegularized[a, s]] → s`), with no condition;
  - Schwarz reflection `Conjugate[f[w]] → f[Conjugate[w]]` and `Abs[f[w]]^2 → f[w] f[Conjugate[w]]`, over real symbols, for the meromorphic heads that are real on the real axis (`Gamma`, `Pochhammer`, `Beta`, `Factorial`, `Binomial`, `BarnesG`, `PolyGamma[k, ·]`). The `Abs` form is kept only when the product then collapses.

  `FullSimplify[Gamma[1 + a, 0], a > 0]` is `Gamma[1 + a]`,
  `FullSimplify[Gamma[x, 0], Re[x] > 0]` is `Gamma[x]`, and
  `FullSimplify[Abs[Gamma[1/2 + I y]]^2, Element[y, Reals]]` is `Pi Sech[Pi y]`.
  `Refine[Abs[Gamma[I y]]^2, Element[y, Reals]]` gives `Pi Csch[Pi y]/y`;
  `Simplify` keeps the input there, because the result scores higher.
- **Equivalences in the special-function engine.** These are scored, so each is kept only when it simplifies:
  - **Regularized forms:** `Gamma[a, z]/Gamma[a] ↔ GammaRegularized[a, z]` and `Beta[z, a, b]/Beta[a, b] ↔ BetaRegularized[z, a, b]`; the symmetry `BetaRegularized[z, a, b] + BetaRegularized[1 − z, b, a] = 1`; and the generalized forms `Beta[z0, z1, a, b]` and `GammaRegularized[a, z0, z1]`.
  - **Incomplete-Beta lattice:** recurrences in both parameters, so `Beta[z, a + 1, b] + Beta[z, a, b + 1]` is `Beta[z, a, b]`.
  - **Recurrences for `Hyperfactorial` and `Subfactorial`.**
  - **`Factorial2` with an argument of known parity:** `Factorial2[2 n + 1]/Factorial2[2 n − 1]` is `1 + 2 n` for integer n.
  - **LogGamma:** `E^(k LogGamma[z]) → Gamma[z]^k`, and the reflection `LogGamma[w] + LogGamma[1 − w] → Log[Pi Csc[Pi w]]` for 0 < w < 1.
  - **Upper negation for an integer index:** `Pochhammer[x, n] = (−1)^n Pochhammer[1 − x − n, n]` and `Binomial[x, k] = (−1)^k Binomial[k − x − 1, k]`.
  - **Beta refold across a shifted basis:** `Beta[a + 1, b] + Beta[a, b + 1]` is `Beta[a, b]`.

The final consolidation sweep accepts a tie in complexity only when it adds no
`Times` node. `FullSimplify[Gamma[1 + a]]` therefore stays `Gamma[1 + a]`,
where it used to become `a Gamma[a]`, while `x Gamma[x]` still folds to
`Gamma[1 + x]`.

One transformation is always passed, whatever the heads: the **separable
stage** (v0.6178), which offers a multivariate exact polynomial as a minimal sum
of separable products through `SeparablePolynomialDecomposition` (see its
section). `FullSimplify[Expand[(3 a b - b^2)^3 (x^2 - y + 1)^2 - (a - b)^2 (x -
y)]]` is `-(a - b)^2 (x - y) + (3 a - b)^3 b^3 (1 + x^2 - y)^2` (LeafCount 38;
`Simplify` gives 197). It gates itself on the expanded form (exact, 2–5 symbol
variables, at least 4 terms, integer powers only) and memoises per call, so
non-polynomial input pays nothing measurable; on a 63-case polynomial corpus it
saves 14% of leaves for +45% FullSimplify time.

**Options** (in addition to the positional assumption):
- `ComplexityFunction -> f` — custom complexity measure (forwarded to `Simplify`).
- `TransformationFunctions -> {f1, ...}` — extra user transforms, merged with the
  relevance-selected set (`Automatic` is always retained).
- `TimeConstraint -> {tLoc, tTot}` — at most `tLoc` seconds per individual
  transformation and `tTot` seconds in total; a bare `t` means `{t, t}` and the
  default is `Infinity`. On a total timeout the plain-`Simplify` result is
  returned, preserving the contract above.

`FullSimplify` is implemented in the Mathilda language
(`src/internal/simp/FullSimplify.m`, loaded at startup) rather than C; see
[`LoadModule`](file-io.md#loadmodule) for the runtime module-loading mechanism it
uses. `Protected`.

```mathematica
In[1]:= FullSimplify[Gamma[x + 1]/Gamma[x]]
Out[1]= x

In[2]:= FullSimplify[LogGamma[x + 1] - LogGamma[x]]
Out[2]= Log[x]

In[3]:= FullSimplify[Erf[x] + Erfc[x]]
Out[3]= 1

In[4]:= FullSimplify[PolyLog[2, z] + PolyLog[2, -z]]
Out[4]= 1/2 PolyLog[2, z^2]

In[5]:= FullSimplify[Surd[x, 3]^3]
Out[5]= x

In[6]:= FullSimplify[Pochhammer[a, n]/Gamma[a + n]]
Out[6]= 1/Gamma[a]

In[7]:= FullSimplify[Gamma[x + 1]/Gamma[x], TimeConstraint -> {1, 5}]
Out[7]= x

In[8]:= FullSimplify[Log[Sec[x] + Tan[x]], -Pi/2 < x < Pi/2]
Out[8]= ArcTanh[Sin[x]]

In[9]:= FullSimplify[Log[Coth[x] - Csch[x]], x > 0]
Out[9]= -ArcCoth[Cosh[x]]

In[10]:= FullSimplify[a + Erf[x] + Erfc[x]]
Out[10]= 1 + a
```

The real-log rules are identities only where the log argument is positive.
`Sec[x] + Tan[x] > 0` holds on `-Pi/2 < x < Pi/2`, and `Coth[x] - Csch[x] > 0`
for `x > 0`. Where the argument is negative the left side picks up an `I Pi`
term, so each rule fires **only when the assumptions prove** its condition
(`Cos[y] > 0` for `Sec ± Tan`; `Sin[y] > 0` for `Csc ± Cot`, `Tan[y/2]`,
`Cot[y/2]`; `y > 0` for `Coth ± Csch`, `Tanh[y/2]`, `Coth[y/2]`; `y` real for
`Cosh ± Sinh`). The proof is interval arithmetic on an affine angle against the
inequality facts in force (a positional assumption, `Assuming`, or
`$Assumptions`); without one the input is returned unchanged:

```mathematica
In[11]:= FullSimplify[Log[Sec[x] + Tan[x]]]
Out[11]= Log[Sec[x] + Tan[x]]

In[12]:= FullSimplify[Log[Sec[x] + Tan[x]], Pi/2 < x < 3 Pi/2]
Out[12]= Log[Sec[x] + Tan[x]]

In[13]:= FullSimplify[Log[Tan[x/2]], 0 < x < Pi]
Out[13]= -ArcTanh[Cos[x]]
```

First-cut limitations: the gamma recurrence matches a literal `+1` shift only
(`Gamma[x + 2]/Gamma[x]` is left unreduced). The identity collection is expected
to grow, and each family lives in its own file under
`src/internal/simp/transforms/`.

**Wave 5 (2026-11).** `FullSimplify[e, a, z]` (a third positional argument) is `FullSimplify::nonopt` and stays unevaluated; `Max`/`Min` refine under the assumptions.

## SeparablePolynomialDecomposition
Rewrites a polynomial as a minimal-length sum of separable products.

- `SeparablePolynomialDecomposition[p, S, T]` writes `p` as
  `Sum[B[[j]] Q[[j]], {j, r}]` with each `B[[j]]` a polynomial in the variables
  `S` only and each `Q[[j]]` one in `T` only, with `r` as small as possible.
  Every factor is passed through `Factor`.

**Features**:
- `Protected`. Implemented in Mathilda code as a package
  (`src/internal/simp/SeparablePolynomialDecomposition.m`, context
  ``SeparablePolynomialDecomposition` ``), loaded at startup.
- `r` is the rank of the `(S, T)` flattening of `p`: its coefficient matrix with
  rows indexed by `T`-monomials and columns by `S`-monomials. The decomposition
  is unique up to a change of basis in `GL(r, Q)`.
- The basis is chosen greedily. The coefficient polynomials with respect to `T`
  are sorted by term count, and a maximal independent subset is taken in that
  order through the pivot columns of `RowReduce[Transpose[M]]`. This favours
  bases that `Factor` recognises; the smallest final expression is not
  guaranteed (minimal formula size is NP-hard).
- Symbols outside `S` and `T`, and numeric constants (`Pi`, `I`), are treated as
  coefficients.
- `0` gives `0`. A non-polynomial `p`, an empty or overlapping `S`/`T`, or a
  non-list block gives `$Failed`.
- **Inexact input** is rationalised with `Rationalize[p, 0]` and the exact form is
  decomposed, so the answer is exact. If inexact numbers survive `Rationalize`
  (only possible inside a held form, which `Rationalize` does not enter),
  `p` is returned unchanged.
- Cost is dominated by `CoefficientRules` and by `RowReduce` on an `m × n`
  rational matrix (`m`, `n` = the numbers of distinct `T`- and `S`-monomials).
  The 27225-term dense rank-1 `Expand[(1 + a + b + c)^8 (1 + x + y + z)^8]`
  takes about 1.3 s, and a rank-32, 11297-term sum about 0.45 s.
- **`FullSimplify` stage** (not `Simplify`'s). `FullSimplify` passes a
  transformation function to Simplify that offers it for each exact polynomial
  (sub)expression in 2–5 variables with at least 4 terms after `Expand`, over
  every unordered split of its variables (2^(n−1) − 1 of them, one orientation
  each). The candidate is kept only if it is a sum (rank ≥ 2) and the whole
  expression gets *strictly* cheaper, so a rank-1 answer (a factorisation) keeps
  Factor's sign convention and Factor keeps its ties. Example:
  `FullSimplify[Expand[(3 a b - b^2)^3 (x^2 - y + 1)^2 - (a - b)^2 (x - y)]]` is
  `-(a - b)^2 (x - y) + (3 a - b)^3 b^3 (1 + x^2 - y)^2` (LeafCount 38; Simplify
  gives 197). In v0.6177 it was a Simplify stage; it cost Simplify
  26% on polynomial input, so it moved.
- Gated by `tests/bench_separable_decomposition.c` (normalised cost and
  doubling-ratio gates).

```mathematica
In[1]:= p = Expand[(3 a b - b^2)^3 (x^2 - y + 1)^2 - (a - b)^2 (x - y)];

In[2]:= SeparablePolynomialDecomposition[p, {a, b}, {x, y}]
Out[2]= -(a - b)^2 (x - y) + (3 a - b)^3 b^3 (1 + x^2 - y)^2

In[3]:= SeparablePolynomialDecomposition[Expand[(a + 2) (x + 1) + (a - 3) (x - 1)], {a}, {x}]
Out[3]= 5 + (-1 + 2 a) x

In[4]:= SeparablePolynomialDecomposition[Expand[(a + 1.5) (x + 2)], {a}, {x}]
Out[4]= 1/2 (3 + 2 a) (2 + x)

In[5]:= SeparablePolynomialDecomposition[Sqrt[a] x, {a}, {x}]
Out[5]= $Failed
```

## SimplifyCount

**Audit wave 4.** Bignum digit counts are exact (`SimplifyCount[10^20 - 1]` is 20).

The complexity measure used by `Simplify` when no `ComplexityFunction` option (or
`ComplexityFunction -> Automatic`) is given.

- `SimplifyCount[expr]`

**Features**:
- `Listable`, `Protected`.
- Per node: a symbol, the integer `0`, or a string counts `1`; a positive integer
  counts its decimal-digit count; a negative integer counts its digits plus one
  for the sign; `Rational[n, d]` counts `SimplifyCount[n] + SimplifyCount[d] + 1`;
  `Complex[re, im]` counts `SimplifyCount[re] + SimplifyCount[im] + 1`; a real
  (machine or MPFR) counts `2`; a function `h[a1, ...]` counts
  `SimplifyCount[h] + Sum SimplifyCount[ai]`.
- Matches the reference's definition, so the integer-digit penalty keeps
  `100 Log[2]` (count 6) ahead of `Log[2^100]` (count 32).

```mathematica
In[1]:= SimplifyCount[100 Log[2]]
Out[1]= 6

In[2]:= SimplifyCount[Log[2^100]]
Out[2]= 32

In[3]:= SimplifyCount[1/2]
Out[3]= 3

In[4]:= SimplifyCount[3.14]
Out[4]= 2
```

## TransformationFunctions
An option for `Simplify` giving the list of functions to apply to try to
transform parts of an expression.

- `TransformationFunctions -> Automatic` — use the built-in collection of
  transformation functions (the default).
- `TransformationFunctions -> {f1, f2, ...}` — use **only** the functions `fi`;
  the built-in pipeline is suppressed.
- `TransformationFunctions -> {Automatic, f1, ...}` — use the built-in
  transformation functions **together with** the `fi`.

**Features**:
- Each `fi` may be any function — a builtin head such as `Together` or `Cancel`,
  or a pure function such as `(# /. a -> 0 &)`.
- Every function is applied to the whole expression and to each of its
  subexpressions; the candidate of lowest complexity (per `ComplexityFunction`)
  is kept, in the same minimum-complexity search used for the built-in
  transforms.
- The option propagates through `Simplify`'s list / relation threading and
  through the inexact-input rationalise/numericalise path.

```mathematica
In[1]:= Simplify[(x^2 - 1)/(x - 1), TransformationFunctions -> {Cancel}]
Out[1]= 1 + x

In[2]:= Simplify[Sin[x]^2 + Cos[x]^2, TransformationFunctions -> {}]
Out[2]= Cos[x]^2 + Sin[x]^2
```

## Refine

**Audit wave 4.** An assumption `x == c` with c a numeric quantity substitutes c for x (`Refine[Sqrt[x^2], x == -3]` is 3).

**Complex parts (v0.7551).** Assumptions about `Re`, `Im`, `Abs` and `Arg` of a
symbol constrain those parts, not the symbol's realness:
- `Refine[Im[x] < 0, Im[x] > 0]` is `False`.
- `Refine[Im[x] == 0, Abs[x] < 1]` stays undecided.
- `c > Abs[b]` does not make `b` real.

The parts' relations are kept, so `Refine[Re[b] < c, c > Abs[b]]` is `True`
(`-Abs[u] <= Re[u], Im[u] <= Abs[u]`, `Re^2 + Im^2 == Abs^2`).

Gives the form an expression would take if its symbols satisfied the assumptions.

- `Refine[expr, assum]` — gives the form of `expr` obtained if the symbols in it
  were replaced by explicit values satisfying `assum`.
- `Refine[expr]` — uses the default assumptions from any enclosing `Assuming`
  construct (`$Assumptions`).

**Equations** (v0.6139). A symbolic equation is not falsified because its two sides differ: `Refine[m == a]` and `Refine[m == Sqrt[a^2]]` stay as they are, as in the reference (they were `False`). The zero test's non-zero verdict decides an equation only when the difference is a constant (`Refine[Sqrt[2] == 1]` is `False`). Otherwise the Reduce entailment decides. When an inequality assumption makes both sides real, it decides over the reals: `Refine[a == b, a > b]` and `Refine[x^2 == -1, x > 0]` are `False`. The Reduce probe is silent. With no relational assumption at all the Reduce entailment over the complexes is skipped, so only the zero test decides: `Refine[(-1)^(1/3) a (a^3)^(1/3) + (a^3)^(2/3) == 0]` stays, as in the reference (it was `True`, because Reduce read Solve's generic "all values" for a branch-cut radical as an identity).

**Options**:
- `Assumptions` (default `$Assumptions`) — default assumptions to append to
  `assum`. Given as an option value it *replaces* `$Assumptions`; the same
  positional/option policy as `Simplify` and `PossibleZeroQ`.
- `TimeConstraint` (default `30`) — seconds to spend on any single condition
  check (a `Reduce`/CAD entailment) before giving up on that transformation.

**Features**:
- `Protected`. Shares the assumption engine with `Simplify` (`AssumeCtx`,
  `apply_assumption_rules`): every rewrite `Refine` applies is one `Simplify`
  also applies. `Refine` is the rewrite-and-decide pass *without* `Simplify`'s
  complexity-minimising search, so it does not, e.g., factor.
- `0^e -> 0` when the assumptions prove `Re[e] > 0`, and `-> ComplexInfinity`
  when they prove a real `e < 0`: `Refine[0^(1 + n), n > -1]` is `0` (the
  evaluator leaves `0^e` alone for a symbolic `e`).
- Assumption-driven rewrites: `Sqrt[x^2] -> x / -x / Abs[x]` (for `x > 0` /
  `x < 0` or `x <= 0` / real), `Abs[x] -> -x` for `x <= 0`,
  `(x^m)^r -> x^(m r)` (for `x >= 0`), `(a^b)^c -> a^(b c)` (for `-1 < b < 1`),
  `a^p b^p -> (a b)^p` (for `a, b > 0`), `Sign[x] -> ±1` and `Arg[x] -> 0 / Pi`
  under sign facts, `Log[x] -> I Pi + Log[-x]` (`x < 0`), `Log[x^p] -> p Log[x]`
  (`x > 0`), `Log[x^2] -> 2 Log[Abs[x]]` and `Log[E^x] -> x` (real `x`),
  `Log[x rest] -> Log[x] + Log[rest]` (positive `x`), `Sin[k Pi] -> 0` and
  `Cos[x + k Pi] -> (-1)^k Cos[x]` (integer `k`), `ArcTan[Tan[x]] -> x` on the
  principal domain, `Re`/`Im`/`Conjugate`/`Arg`/`Abs` of real-symbol expressions
  (e.g. `Abs[a + b I] -> Sqrt[a^2 + b^2]`), `Re[z] -> z` / `Im[z] -> 0` for a
  provably-real `z`, with `Re`/`Im` distributed over the provably-real terms of a
  sum. So `Refine[Re[Log[b]], b > 0]` is `Log[b]`, not the sign-agnostic
  `Log[b^2]/2`, and `Refine[Re[-I Pi - Log[a] + Log[b]], a > 0 && b > 0]` is
  `-Log[a] + Log[b]`,
  `Floor`/`Ceiling`/`Round`/`IntegerPart`/`FractionalPart` and `Mod` under
  integer / interval / modular facts. A `DirectedInfinity[d]` whose direction
  has a decidable sign settles to its canonical form
  (`Refine[DirectedInfinity[1/(s - 1)], s > 1] -> Infinity`,
  `DirectedInfinity[1 - s] -> -Infinity`); an undecidable direction is left
  as it is. The per-symbol rule synthesis is pruned to
  the symbols the target actually uses, so a large assumption set does not
  overflow the rule buffer.
- Predicate decisions: `Element[x, dom]` via the assumption-aware domain
  prover (including compound expressions, and the sign domains
  `Positive`/`Negative`/`NonNegative`/`NonPositive`); equations via the
  assumption-aware zero test **plus** equality-substitution
  (`Refine[a == b, a - b == 0] -> True`); inequalities and their logical
  combinations via the `Reduce`/CAD entailment (`P` is `True` iff `assum && !P`
  is unsatisfiable over the reals). Quantities appearing algebraically in
  inequalities are assumed real. The zero test is sound under coupling equality
  assumptions: it never reports a genuine identity as non-zero (it downgrades to
  undecided rather than sampling points the assumptions exclude).
- `Arg[c r] -> Arg[c]` for a numeric constant `c` and a provably positive `r`
  (a sum is factored first): `Refine[Arg[(-a - I Sqrt[3] a)/2], a > 0]` is
  `-2/3 Pi`, `Refine[Arg[(-1 + I) a], a > 0]` is `3/4 Pi`.
- The Reduce-backed sign proof behind `Sign`/`Abs`/`Arg`/`Sqrt[p^2]` runs only
  on a provably real `p`. Over the reals, both `p > 0` and `p <= 0` are
  unsatisfiable for a non-real `p`, so the proof was vacuous:
  `Refine[Arg[-a + I a], a > 0]` was `0` and `Refine[Abs[-a + I a], a > 0]`
  was `-a + I a`. A sign is now read only when the realness is provable.
- Sign facts that follow by transitivity along an inequality chain are known
  to the fast sign prover: `a > b > 0` (or `a > b && b > 0`) gives `a > 0`, so
  `Refine[Sqrt[a^2], a > b > 0]` is `a`, `Refine[Abs[a], a >= b >= 1]` is `a`
  and `Refine[Sqrt[a^2], a < b < 0]` is `-a`. A chain whose far end has no
  known sign (`a > b` alone) decides nothing. The closure is computed once,
  when the assumption context is built, so it costs no Reduce call per query.
- Purely symbolic/structural: no packed/NDArray kernel and no `Compile[]`
  lowering (it returns symbolic expressions, not machine numbers).

```mathematica
In[1]:= Refine[Sqrt[x^2], x > 0]
Out[1]= x

In[2]:= Refine[Sqrt[x^2], Element[x, Reals]]
Out[2]= Abs[x]

In[3]:= Refine[Sign[x^2 - x y + y^2 + 1], Element[x | y, Reals]]
Out[3]= 1

In[4]:= Refine[a^2 - b^2 + 1 == 0, a + b == 0]
Out[4]= False

In[5]:= Assuming[x > 0, Refine[Sqrt[x^2 y^2], y < 0]]
Out[5]= -x y
```

**Wave 4 G8.** Boole[c] and ConditionalExpression[v, c] whose condition the assumptions decide are settled: Boole to 1 / 0, the conditional to v / Undefined (`Refine[Boole[x > 0], x > 0]` is 1). Simplify with assumptions does the same first.

**Wave 5 (2026-11).** `Max`/`Min` with an argument the assumptions prove dominates the rest refine to it; a `Piecewise` case the assumptions decide is taken or dropped; `Sqrt[x^(2k)]` is `Abs[x]^k` for real `x` (so `Sqrt[x^4]` is `x^2`); `NotElement` is decided as the negation of `Element`.

## Assuming
Evaluates an expression with extra assumptions in effect.

- `Assuming[assum, expr]` — evaluates `expr` with `assum` appended to
  `$Assumptions`, so `assum` is included in the default assumptions used by
  functions such as `Simplify`.

**Features**:
- `HoldRest`, `Protected` (the assumption argument evaluates; the body is held
  until the assumption is in scope).
- Effectively `Block[{$Assumptions = $Assumptions && assum}, expr]`, so nested
  `Assuming` calls compose and the rebinding of `$Assumptions` is restored on
  exit. Lists of assumptions are converted to conjunctions.

```mathematica
In[1]:= Assuming[x > 0, Simplify[Sqrt[x^2 y^2], y < 0]]
Out[1]= -x y
```

## $Assumptions
The default setting for the `Assumptions` option used by `Simplify` and other
functions that take assumptions.

**Features**:
- A system symbol with default `OwnValue` `True` (no assumptions). `Assuming`
  temporarily extends `$Assumptions` for the duration of its body.

```mathematica
In[1]:= $Assumptions
Out[1]= True
```

## Element

**Audit wave 4.** An approximate number is not in Integers, Rationals, Algebraics or Primes (`Element[2., Integers]` is False).

**Numeric non-integers (v0.7548).** An exact numeric quantity whose value is
bounded away from every integer, or lies off the real axis, is not in Integers:
`Element[(-1 + 1/Pi)/2, Integers]` and `Element[E^2, Integers]` are False. This
is a negative certificate only. A value within the margin, such as
`Sin[1]^2 + Cos[1]^2` (exactly 1), stays undecided.

Tests domain membership, consulting the current assumptions.

- `Element[x, dom]` — returns `True` if `x` is provably an element of `dom` under
  the current `$Assumptions`, `False` if it is provably not, and stays
  unevaluated otherwise.

**Features**:
- `Protected`.
- Supported domains: `Integers`, `Rationals`, `Reals`, `Algebraics`, `Complexes`,
  `Booleans`, `Primes`, `Composites`.
- An infinity (`Infinity`, `-Infinity`, `I Infinity`, `ComplexInfinity`) is in none of the
  numeric domains: `Element[Infinity, Reals]` and `Element[ComplexInfinity, Complexes]` are
  `False`, so `NotElement[Infinity, Reals]` is `True` (audit Element#3, NotElement#3).
- Numeric and structural literals decide directly. Symbolic queries consult
  `$Assumptions`, honouring the `Integer ⊆ Rational ⊆ Algebraic ⊆ Real ⊆ Complex`
  lattice.
- Exact constants in `Integers`, `Rationals` and `Algebraics` (v0.6461):
  - A symbol-free algebraic number decides from its canonical algebraic form.
    Algebraic numbers include rationals, radicals, `I`, roots of unity, `Root`
    and `GoldenRatio`. `Element[Sqrt[2], Rationals]` is `False`;
    `Element[(1 + Sqrt[2])^2 - 2 Sqrt[2], Integers]` is `True`.
  - `c0 + c1 T^k` is `False` in all three domains, by Lindemann and
    Hermite–Lindemann. Here `c0` and `c1` are algebraic, `c1` is certified
    non-zero, `k` is a non-zero rational, and `T` is one of `Pi`, `E`,
    `Log[r]` or `E^r` with `r` rational. Examples: `Element[Log[2], Rationals]`,
    `Element[1 + 3 Pi^2, Algebraics]`.
  - Any other constant stays unevaluated, since its status is unknown or not
    certified: `Pi + E`, `E Pi`, `EulerGamma`, `Catalan`.
- `Element[{x1, ..., xN}, dom]` and `Element[x1 | ... | xN, dom]` are shorthand
  for the conjunction `Element[x1, dom] && ... && Element[xN, dom]`: `True` /
  `False` if every component decides, otherwise unevaluated (and treated as a
  joint per-variable fact by `Simplify`).

```mathematica
In[1]:= Element[7, Primes]
Out[1]= True

In[2]:= Element[5/2, Integers]
Out[2]= False

In[3]:= Element[1 + I, Reals]
Out[3]= False

In[4]:= Element[x, Reals]
Out[4]= Element[x, Reals]
```

**Wave 5 (2026-11).** Decidable non-members: non-integers are not prime or composite, integers below 2 are not composite, numbers and strings are not `Booleans`, an exact quantity plainly off the real axis (`I Sqrt[2]`) is not real. New domains `PositiveIntegers`, `NonNegativeIntegers`, `NegativeIntegers`, `NonPositiveIntegers`.

## Internal`SimplifyStats, Internal`SimplifyStatsReset
Per-stage counters and CPU time for `Simplify`: which stage of the first-winner chain
produced the answer, and where the time went.

**Features**:
- `Internal`SimplifyStats[]` is an Association: `"Winner"` (the core-chain stage whose
  result the outermost `Simplify` returned: `ConstantFieldPre`, `RationalTop`,
  `TrigExpVanish`, `NestedConstantField`, `AlgebraicFieldTop`, `TogetherExtension`,
  `TrigRationalTop` (also when its shifted run, stage `TrigRationalShifted`, proved `0`), `ConstantFieldTrig`, `InnerRadical`, `AlgebraicAtomsZero`, `BottomUpTop` or `ZeroFactor`), `"PostMadeZero"` (a post-pass turned a non-zero
  chain result into `0`), and `stage -> {calls, wins, cpu}` for every stage entered.
  The stages also include `simp_dispatch`'s per-node chain (`Dispatch`,
  `DispatchAlgebraicField`, `DispatchRadicalRational`, `DispatchSpecialFunctions`,
  `DispatchSplit`) and its shape pipelines (`PipelinePolynomial`, `PipelineRational`,
  `PipelineLogExp`, `PipelineTrig`, `PipelineGeneral`). CPU is inclusive: a stage is charged
  for the dispatches beneath it.
- Collected only when the environment variable `MATHILDA_SIMP_STATS=1` is set, or after
  `Internal`SimplifyStatsReset[True]`; otherwise each hook is one branch and no clock read.
- `"Open" -> {{stage, cpu so far}, ...}` lists the stages still open, outermost first:
  after an abort (`TimeConstrained`) it names the stage the time ran out in.
- `Internal`SimplifyStatsReset[]` zeroes the counters; `Internal`SimplifyStatsReset[True |
  False]` also switches collection on or off.
- Read after every case by the Simplify testbed (benchmark 267,
  `tools/simplify_testbed/`).

```mathematica
In[1]:= Internal`SimplifyStatsReset[True];
        Simplify[D[Log[x + Sqrt[1 + x^2]], x] - 1/Sqrt[1 + x^2]];
        Internal`SimplifyStats[]["Winner"]
Out[1]= "RationalTop"
```

## $SimplifyDebug
A system symbol that turns on tracing of `Simplify`'s transform pipeline.

**Features**:
- Default `False`. When set to `True`, `Simplify` prints one line per transform
  invocation to **stderr**, in the form
  `/<TransformName>/: <input> -> <output> [<elapsed> ms]`. Useful for diagnosing
  slow or hanging `Simplify` calls and runaway candidate-set growth. The value is
  read directly off the `OwnValue`, so there is no cost when it is `False`.

```mathematica
In[1]:= $SimplifyDebug = True; Simplify[a x + b x]; $SimplifyDebug = False;
(* stderr: *)
(* /PythagCanon/: a x + b x -> a x + b x [0.01 ms]                    *)
(* /TanAddition/: a x + b x -> a x + b x [0.00 ms]                    *)
(* ...                                                                *)
```
