# Algebra

Algebraic manipulation of rational and polynomial expressions: rational-expression normal forms (`Numerator`, `Denominator`, `Cancel`, `Together`, `Apart`), resultant-based tools, and minimal and irreducible-polynomial predicates. The equation solver (`Solve`, `Root`, `ToRadicals`, ...) lives in [`solutions-of-equations.md`](solutions-of-equations.md).

## Numerator

**Audit wave 4.** For a complex number with bignum-rational parts the common denominator is computed exactly (`Numerator[1/10^30 + I]` is `1 + 10^30 I`).


Gives the numerator of an expression.
- `Numerator[expr]`

**Features**:
- `Protected`, `Listable`.
- Picks out terms which do not have superficially negative exponents.
- Can be used on rational and complex numbers.
- A power of zero with a symbolic exponent is one atom of the numerator, never split over its exponent: `Numerator[0^(1 - a)]` is `0^(1 - a)` and `Denominator[0^(1 - a)]` is `1` (`0^(1 - a)` is not `0/0^a`). `Together`, `Cancel`, `Factor` and the other rational-function heads read it the same way: `Together[0^(1 - a)/(a - 1) + c]` is `(0^(1 - a) - c + a c)/(-1 + a)`.

```mathematica
In[1]:= Numerator[(x-1)(x-2)/(x-3)^2]
Out[1]= (-2 + x) (-1 + x)

In[2]:= Numerator[3/7 + I/11]
Out[2]= 33 + 7 I
```

## Denominator

**Audit wave 4.** For a complex number with bignum-rational parts the common denominator is the exact LCM (`Denominator[(10^30 + I)/7^25]` is `7^25`).


Gives the denominator of an expression.
- `Denominator[expr]`

**Features**:
- `Protected`, `Listable`.
- Picks out terms which have superficially negative exponents.
- Can be used on rational and complex numbers.
- A power of zero with a symbolic exponent stays whole in the numerator (see `Numerator`).

```mathematica
In[1]:= Denominator[(x-1)(x-2)/(x-3)^2]
Out[1]= (-3 + x)^2

In[2]:= Denominator[3/7 + I/11]
Out[2]= 77
```

**Wave 5 (2026-11).** `Trig -> True` (also for `Numerator`): `Denominator[Tan[x], Trig -> True]` is `Cos[x]`.

## Cancel


Cancels out common factors in the numerator and denominator of an expression.
- `Cancel[expr]`
- `Cancel[expr, Extension -> alpha]`
- `Cancel[expr, Modulus -> p]`

**Features**:
- `Protected`, `Listable`.
- **Radicals of polynomials next to constant algebraic numbers** (radical
  function-field work). As for `Together`: each radical of a non-constant
  radicand is an independent kernel over the number field of the constants, a
  sum is cancelled term by term, and every term with a denominator is one
  fraction. `Cancel[Together[dF]]` of the reported `GeneralisedGoursat`
  derivative is one fraction in 6 ms; before, `Together` had not combined it
  and `Cancel` changed nothing.
- **Factored rational-function engine** (v0.6072, `src/poly/ratfun.c`). A
  rational function over Q in symbols and transcendental kernels (`Log[u]`, the
  inverse trig/hyperbolic functions, `E^(k u)`, inert heads `x[3]`) is converted
  into FLINT once, as `c * prod p_i^e_i` with every `p_i` primitive, and reduced
  there: the denominator factors are split into their monomial content and made
  pairwise coprime, and each numerator factor is split against them by gcd.
  The terms of a sum are cancelled one by one and not combined; a term with
  nothing to cancel is returned unchanged. A univariate input runs on dense
  `fmpz_poly`. Typically 3–70× faster than before: a degree-1000 gcd
  88 ms → 1.2 ms, 6-variable sparse 21 ms → 5.8 ms. Algebraic constants (`I`,
  `Sqrt[2]`), radicals, `Tan`/`Cot`/`Sec`/`Csc` (and their hyperbolic
  counterparts) and inexact numbers keep the paths below.
- **`Sin`, `Cos`, `Sinh`, `Cosh` and derivatives of unknown functions are
  kernels** of the factored engine: each `Sin[u]`, `Cos[u]`, `f[x]`,
  `Derivative[n][f][x]` is an independent polynomial variable (no identity
  between them is applied, `Sin^2 + Cos^2` stays), so
  `Cancel[(Sin[x]^2 - Cos[x]^2)/(Sin[x] - Cos[x])]` is `Cos[x] + Sin[x]` and
  `Cancel[(f'[x]^2 - f[x]^2)/(f'[x] + f[x])]` is `-f[x] + f'[x]`. An answer
  that would leave such a trig atom alone in a denominator (where evaluation
  would rewrite it to `Csc`/`Sec`/`Tan`) keeps the other paths. Also fixed: an
  internal (expanded-form) `Cancel` kept a term whose only cancellation was a
  monomial as written (`c/(c + c^2)` is `1/(1 + c)`).
- **`Modulus -> p`** (v0.6072) cancels over the integers modulo a prime `p`.
  `Modulus -> 0` is the default; a composite modulus is `Cancel::modp` and the
  call stays unevaluated; a nonzero modulus with an `Extension` is
  `Cancel::mext`. One variable (v0.6076): `Cancel[(x^4 - 1)/(x^6 - 1), Modulus
  -> 7]` is `(1 + x^2)/(1 + x^2 + x^4)`. A term with nothing to cancel and
  one denominator factor keeps its form with the coefficients reduced:
  `Cancel[(8 x + 1)/(x + 9), Modulus -> 7]` is `(1 + x)/(2 + x)`.
- **A power whose exponent depends on a variable is one generator**
  (v0.6050). `y^(1/(a - 1))` is opaque exactly as `y^k` is, so the
  embedded-rational soundness gate no longer reads the `1/(a - 1)` in its
  exponent as a rational subterm: `Cancel[(a^2 - 1) y^(1/(a - 1))/(a - 1)]` is
  `y^(1/(-1 + a)) + a y^(1/(-1 + a))`.
- Threads over equations, inequalities, logic functions, and sums dynamically.
- Evaluates greatest common divisors via polynomial GCD derivations avoiding extraneous expansions.
- Handles a single symbolic base appearing with rational fractional exponents (e.g. `Sqrt[y]`, `y^(1/3)`) by treating it as an algebraic generator: substitutes `y -> g^m` where `m` is the LCM of denominators, runs the polynomial cancellation in `g`, then substitutes back.
- A **sum** base `B` of the generator is rewritten wherever its terms occur, not only as a whole node: `x (2 + y)` holds `B = 2 + y` whole, but `2 + y + Sqrt[2 + y] + ...` holds it flattened into a larger sum, and both get `B -> g^m` (v0.6760). Before, only the whole node was rewritten, so `Cancel[(1 + x)/(2 + y + Sqrt[2 + y] + x Sqrt[2 + y] + x (2 + y))]` kept its factor `1 + x`; it is now `1/(2 + y + Sqrt[2 + y])`.
- The algebraic-generator pass runs `Together` on the substituted form (not just GCD-cancellation), so inputs whose `g`-substituted denominator is a Plus of terms with different `g`-denominators (e.g. `1/(g^2 - 1/g)` from `1/(y^(2/3) - 1/y^(1/3))`) are handled correctly.
- Extracts algebraic-constant atoms (`Sqrt[2]`, `Sqrt[3]`, `CubeRoot[5]`, `2^(2/3)`, ...) that appear in every summand of *both* numerator *and* denominator and divides them out before the polynomial GCD step. Closes a long-standing gap where `PolynomialGCD[Sqrt[2], Sqrt[2] + Sqrt[2] x^4]` returns 1 (the integer-content recursion treats `Sqrt[2]` as having content 1), so cancellations whose only shared factor was an algebraic constant survived as-is. The pass is intentionally narrow — only `Power[integer, rational/non-integer]` factors are eligible — to avoid disturbing the rational-function intermediates that the integration dispatcher pattern-matches against.
- **Option `Extension -> alpha`** (Phase 0 of the Integrate plan) cancels common factors over `Q(alpha)` instead of `Q`. Implementation: lifts numerator and denominator into `Q(alpha)[x]` via the QAUPoly machinery, runs `qaupoly_gcd`, divides both sides by `g`, and re-renders. Works for single-fraction inputs; `Plus` inputs (sums of fractions) currently fall back to the no-extension path because `PolynomialQuotient` does not yet accept `Extension` (Phase 0.5 follow-up).
- **Native `AlgebraicNumber`-coefficient path.** A single univariate fraction whose coefficients are `AlgebraicNumber[θ, {..}]` over one number field `Q(θ)` (the ParallelMixedTower assembly / incidental-`Q(i)` DSolve representation) is reduced natively over `K(x)` as a pair of FLINT `gr_poly` over the antic number-field ring (`gr_poly_gcd` + exact division; divexact reporting success certifies the result). Value-equal and fully reduced; declines to the generic path on any doubt.
- **Native MULTIVARIATE number-field GCD (`flint_field_gcd`, v0.230).** Everything above is univariate — `gr_poly` over an antic `nf_t` is `K[x]` and nothing wider — so a gcd over `K[x_1..x_n]` fell through to the classical pseudo-remainder sequence, whose content is INTEGER content; a coefficient in `K` contributes content 1, so the K-content was never stripped and the first pseudo-remainder `lc(B)*A - lc(A)*B` vanished identically, making `PolynomialGCD[f, g]` return the SECOND OPERAND (`docs/notes/MATHILDA_DIVERGENCES.md` A26). The replacement is the classical modular (Encarnación) algorithm — FLINT has no multivariate GCD over a number field, so the work is done by `fq_nmod_mpoly_gcd` in the residue fields of `M mod p` (which must be *split* into its irreducible factors and CRT'd back, since for a non-cyclic Galois group such as `Q(√2, √3)` no prime keeps `M` irreducible), then CRT across primes and rational reconstruction. Every result is certified before return: the candidate is monic so its leading monomial is tau-free while `M`'s is `tau^n`, which makes `{G, M}` a Gröbner basis and `fmpq_mpoly_divrem_ideal` an exact decision procedure for divisibility over `K`. Both coefficient spellings are accepted, radicals (including nested ones) being mapped into one common field — cached by atom set, since building it is a qqbar primitive-element search that dominated the cost — and rendered back through the product basis of the caller's own atoms (radicals in, radicals out); a *parametric* radical like `Sqrt[k]` is declined and stays with `flint_parametric_sqrt_gcd`. The answer is the MONIC associate — a gcd over a field is fixed only up to a constant of that field. Anything the engine declines has its classical-path answer checked for divisibility and replaced by `1` if it fails. `MATHILDA_NO_FIELD_GCD=1` disables it.
- **Stress-hardened (v0.232).** The failure mode of a modular GCD is a *decline*, not a wrong answer: the post-check above then returns `1`, which is a valid common divisor and so passes everything downstream while the real gcd is lost. Pushed on coefficient size, field degree, term count and variable count, the v0.230 engine turned out to do exactly that in two whole classes. Its coefficient ceiling was **~831 bits** — `FG_MAX_PRIMES 64` × 29-bit primes is 1856 bits of modulus, and rational reconstruction needs about twice the coefficient size — now past 13,000 bits, with 62-bit primes and the cap demoted to a backstop (safe because the certificate, not the budget, is what makes the answer correct, so extra primes only cost time). And **every degree-6 radical field** declined, from a cause upstream in the qqbar compositum: it chose a primitive element by trial membership, which does not escalate past 64 bits of working precision when the generator has degree ≤ 6, so degrees 2–5 (resolved inside 64 bits) and 7+ (allowed to escalate) worked while 6 alone failed; the primitive element is now chosen by *degree*, since `alpha + c*b` always lies in `Q(alpha, b)` and so generates it exactly when the degrees agree. The product-basis render-back also gave up whenever the operands mentioned more atoms than a basis needs — `Expand` folds `Sqrt[2] Sqrt[3]` into `Sqrt[6]`, so a `Q(√2, √3)` problem has three atoms and a product basis of 8 against `[K:Q] = 4` — and now selects atoms greedily until the product reaches `n`. Speed came from choosing primes that split *least*, one multivariate gcd running per irreducible factor of `M mod p`: 2.4–2.6× less residue-field work, and 628-term operands from 63 ms to 30 ms. `MATHILDA_FIELD_GCD_STATS=1` prints the per-stage profile; `tests/bench_field_gcd.c` is the standing gate, every case built as `d·u`, `d·v` and required to come back an associate of `d`.
- **`Root[]`-object generators (A14b).** The extension generator resolved by `qa_resolve_extension` — shared by `Cancel`, `Together`, `PolynomialGCD`/`LCM`/`Quotient`/`Remainder`/`QuotientRemainder`, `Factor`, and `IrreduciblePolynomialQ` under both `Extension -> alpha` and `Extension -> Automatic` — now recognises a `Root[Function[...], k]` object alongside `Sqrt`/`Power[c, p/q]`/`I`/roots-of-unity/nested radicals. The Root's defining polynomial (both the named-`Function[t, body]` and Slot-`Function[body]` shapes) becomes the minimal polynomial of `Q(c)`, made monic over `Q`; the result renders in terms of the Root object (index `k` preserved). E.g. `PolynomialGCD[x^5 - x + 1, tau0 - c, Extension -> Automatic]` with `c = Root[2869 #1^5 + … &, 1]` now returns the genuine degree-1 gcd over `Q(c)` instead of the trivial `1`. A **reducible** Root defining polynomial is declined (the abstract field needs an irreducible relation), so such an input falls back to the gcd over `Q` rather than risking a wrong answer.

```mathematica
In[1]:= Cancel[(x^2 - 1) / (x - 1)]
Out[1]= 1 + x

In[2]:= Cancel[(x - y)/(x^2 - y^2) + (x^3 - 27)/(x^2 - 9)]
Out[2]= (9 + 3 x + x^2)/(3 + x) + 1/(x + y)

In[3]:= Cancel[(y - 1)/(Sqrt[y] - 1)]
Out[3]= 1 + Sqrt[y]

In[4]:= Cancel[(y - 1)/(y^(1/3) - 1)]
Out[4]= 1 + y^(1/3) + y^(2/3)

In[5]:= Cancel[1/(y^(2/3) - 1/y^(1/3))]
Out[5]= y^(1/3)/(-1 + y)

In[6]:= Cancel[(x^2 - 2)/(x - Sqrt[2]), Extension -> Sqrt[2]]
Out[6]= Sqrt[2] + x

In[7]:= Cancel[(x^3 - 2)/(x - 2^(1/3)), Extension -> 2^(1/3)]
Out[7]= 2^(2/3) + 2^(1/3) x + x^2

In[8]:= Cancel[Sqrt[2]/(Sqrt[2] + Sqrt[2] x^4)]
Out[8]= 1/(1 + x^4)

In[9]:= Cancel[(Sqrt[2] x + Sqrt[2] y)/(Sqrt[2] + Sqrt[2] x)]
Out[9]= (x + y)/(1 + x)
```

**Wave 5 (2026-11).** `Trig -> True`: the circular functions as rational functions of `Sin`/`Cos`, reduced modulo `Sin^2 + Cos^2 == 1` (`Cancel[(1 - Cos[x]^2)/Sin[x], Trig -> True]` is `Sin[x]`).

## RatCanonNormalize, RatCanonCancel

Internal test entry points of the rat_canon engine (`src/poly/ratcanon.c`), the unified rational-function normaliser that `Together` and `Cancel` try first on exact single-argument input. They expose the engine's raw answer so it can be tested on its own. They are not user-facing functions: use `Together` and `Cancel`. `RatCanonPrototype` is the Phase-1 prototype of the same engine.

- `RatCanonNormalize[expr]`: one canonical fraction, Together mode.
- `RatCanonCancel[expr]`: cancels each top-level term of a sum separately without combining them, Cancel mode.

**Features**:
- `Protected`.
- **Pipeline.** `rat_canon_build` turns `expr` into one generator tower. Transcendental kernels (`E^x`, `Log[x]`, ...) become free generators, with commensurate exponentials collapsed to one fundamental generator and logs never expanded. `I`, radicals and roots of unity become algebraic generators carrying their minimal relation. `rat_canon_reduce` then calls `flint_tower_reduce`: one combine over the free ring, a reduction modulo the relation ideal, and a re-cancel. A number-field GCD (`rat_canon_nf_complete`) completes a pre-formed cancellation when a radical is left in the denominator.
- **Output form.** The leading term of the denominator is made positive, and the denominator comes out expanded. `Together` can present the same fraction differently: `Together[1/(x - 1) - 1/(x + 1)]` keeps the denominator factored.
- **Declines.** The call stays unevaluated on inexact input, on kernels outside the tower (such as `Sin`), on any other argument count, and on radical forms that only the classical `Together`/`Cancel` cascade handles. That cascade is what `Together` and `Cancel` fall back to.

```mathematica
In[1]:= RatCanonNormalize[1/(x - 1) - 1/(x + 1)]
Out[1]= 2/(-1 + x^2)

In[2]:= RatCanonNormalize[(E^(2 x) - 1)/(E^x - 1)]
Out[2]= 1 + E^x

In[3]:= RatCanonNormalize[1/(1 + I x) + 1/(1 - I x)]
Out[3]= 2/(1 + x^2)

In[4]:= RatCanonNormalize[(x^2 - 2)/(x - Sqrt[2])]
Out[4]= Sqrt[2] + x

In[5]:= RatCanonNormalize[x/(5 - x^2)]
Out[5]= -x/(-5 + x^2)
```

```mathematica
In[1]:= RatCanonCancel[(x^2 - 1)/(x - 1) + (y^2 - 4)/(y - 2)]
Out[1]= 3 + x + y

In[2]:= RatCanonCancel[1/x + 1/y]
Out[2]= 1/x + 1/y

In[3]:= RatCanonCancel[(y - 1)/(y^(1/3) - 1)]
Out[3]= 1 + y^(1/3) + y^(2/3)

In[4]:= RatCanonCancel[1 + Sin[x]/x]
Out[4]= RatCanonCancel[1 + Sin[x]/x]
```

## Together

**Approximate coefficients at their own magnitude** (issue #228). `Together`, `Cancel`, `Apart`, `PolynomialGCD` and `PolynomialLCM` work on the rationalisation of an approximate input. They used to numericalise the exact answer as written, so its content and coefficients carried the size of the rationalisation's integers: `Together` of the issue's `E^(-t)`, `E^(-2 t)` sum was `7.7*^-50 (6.5*^48 - ...)/E^(2.0 t)`, `Apart[(x + 0.3)/((x + 0.7769020215688299) (x + 0.123))]` was `270.68/(123. + 1000. x) + ...`, and `Cancel` of `(x^2 - 0.7769...^2)/(x - 0.7769...)` was `141352. (-405. + 671. x^2)/(...)`. The exact answer is now rescaled first. Each sum that is a factor (or a factor of a term of a top-level sum) is divided by the coefficient of its last term, and those coefficients form the numeric content, which stays in front, as the reference writes it: `Together[1/(2.0 x + 3.0)]` is `0.5/(1.5 + x)`, the issue's input is `(0.5 + 0.135116 I) ((0.863889 - 0.503682 I) + E^t)/E^(2 t)`, and `Apart` gives `0.270683/(0.123 + x) + 0.729317/(0.776902 + x)`. A content times a single sum is distributed, so `Together[0.25 x + 0.5 y]` is `0.25 x + 0.5 y`. For `PolynomialGCD` and `PolynomialLCM` the leading coefficients are dropped, since the answer is defined up to a constant: `PolynomialLCM[x + 0.7769, x + 0.123]` is `(0.123 + x) (0.7769 + x)` (it was `(0.123 + x) (3.68*^10 + 4.74*^10 x)`). An exact symbolic exponent stays exact: `Together[0.5 E^(t/2) + 1.0/(1 + E^t)]` keeps `E^(t/2)` and `E^(3 t/2)` (they were `E^(0.5 t)`, `E^(1.5 t)`). `Factor`'s monic normal form (issue #124) now also takes a Gaussian-rational leading coefficient, so `Factor` of the issue's input matches `Together`'s.

**Audit wave 4.** `Trig -> True` combines over the circular functions as rational functions of Sin and Cos: `Together[Tan[x] + 1, Trig -> True]` is `(Cos[x] + Sin[x]) Sec[x]`.

**Registered defaults.** `Extension -> None`, `Modulus -> 0` and `Trig -> False`, spelled out or written with `:>`, are the plain call in `Together`, `Cancel` and `Apart`: `Together[1/x + 1/(x + 1), Extension -> None]` is `(1 + 2 x)/(x (1 + x))` (the denominator came back expanded), and the `:>` forms stayed unevaluated.


Puts terms in a sum over a common denominator, and cancels factors in the result.
- `Together[expr]`
- `Together[expr, Extension -> alpha]`
- `Together[expr, Modulus -> p]`

**Features**:
- `Protected`, `Listable`.
- **Radicals of polynomials next to constant algebraic numbers: one fraction**
  (radical function-field work). A sum of fractions over radicals of
  non-constant radicands (`(8 + x^3)^(1/3)`, `(1 + x^2)^(1/4)`, `x^(1/3)`)
  whose coefficients carry constant algebraic numbers (`2^(1/3)`,
  `(-1)^(1/3)`, `Sqrt[3]`, `I`, `Root` objects) is now ONE fraction, as in the
  reference. Each radical is an independent kernel over the number field `K`
  of the constants (`nfrat_radical_kernels`, `src/poly/nfrat.c`): one generator
  `g` per radicand as written, `B^(p/q) -> g^(p Q/q)` with `Q` the lcm of that
  radicand's indices (an integer power of one principal radical is exact), and a
  bare-symbol radicand eliminated (`x -> g^Q`, so the common `Sqrt[x]` of
  `1/(x + Sqrt[x]) + Sqrt[2]` cancels:
  `(1 + Sqrt[2] Sqrt[x] + Sqrt[2] x)/(Sqrt[x] (1 + Sqrt[x]))`). No other relation
  is applied and nothing is rationalised, so the radicals stay in the
  denominator: `Together[1/(1 + y) + 1/(2^(1/3) - y)]` with
  `y = (8 + x^3)^(1/3)` is `(-1 - 2^(1/3))/((1 + y) (-2^(1/3) + y))` (it came back
  uncombined). The reported 12-term derivative of a `GeneralisedGoursat`
  antiderivative over `Q(2^(1/3), (-1)^(1/3), Sqrt[3])` was a sum of separate
  fractions after 0.5 s; it is one fraction after 0.08 s. Without a constant
  atom the radicals keep the generator paths below (which also apply their
  relations). An identity that vanishes once the radicals' relations are
  applied (`D[Integrate[f, x], x] - f` over a cube-root tower) is still `0`: the
  relation-aware zero test runs first (inputs up to 4000 leaves). A constant
  field whose a-priori degree bound passes 32 (`2^(1/3)`, `3^(1/6)`,
  `37^(1/3)`: 54) is left to the paths below, since building its primitive
  element costs more than they do. The semantics checked against the reference
  are unchanged: a numeric algebraic denominator is not rationalised
  (`Together[x/(1 + Sqrt[2]) + 1]` is `(1 + Sqrt[2] + x)/(1 + Sqrt[2])`) and a
  `Root` power is not reduced.
- **The render-back finds a spanning set of atoms** (radical function-field
  work). The answer of a number-field computation is written back over the
  product basis of the caller's own constants; the greedy choice of atoms could
  take one the earlier ones already generate (`2^(2/3)` after `2^(1/3)`) and miss
  a spanning set that exists (`{2^(1/3), (-1)^(2/3), Sqrt[3]}`, degree 12), and
  the whole computation then declined; more than 8 atoms (12 occur in a
  `GeneralisedGoursat` derivative) also declined. A failed greedy choice is now
  followed by a greedy choice that takes an atom only when its powers times the
  current product basis have full rank, over up to 32 atoms, and then by every
  subset of the right degree (up to 10 atoms).
- **Numeric radicals in denominators** (v0.6624). A sum of fractions whose denominators differ by a numeric algebraic unit now combines when the numerators carry symbolic parameters: `Together[b/(Sqrt[2] + 2 u) + a/(1 + Sqrt[2] u)]` is `(Sqrt[2] a + b)/(Sqrt[2] + 2 u)` (it came back uncombined), `Together[x (1/(1 + Sqrt[2] t) + 1/(1 - t))]` is one fraction, and `PolynomialLCM[1 + u, 1 + Sqrt[2] u, 1 + 2 u + u^2, 1 + 2 Sqrt[2] u + 2 u^2]` is the least `(1 + Sqrt[2] u)^2 (1 + 2 u + u^2)` (it was the product of all four). The exact polynomial division now divides by a numeric radical constant (`Sqrt[2]`, `1 + Sqrt[2]`, `2^(1/3)`) through its exactly computed inverse; a symbolic radical (`Sqrt[c]`) is still not a unit. `Cancel[(x^2 - 2 y^2)/(x - Sqrt[2] y)]` is `x + Sqrt[2] y`, as the univariate `Cancel[(x^2 - 2)/(x - Sqrt[2])]` already was.
- **A power with an inexact exponent is an opaque generator** (v0.6454). `Together`, `Cancel`, `Apart`, `Factor`, `FactorSquareFree`, `PolynomialGCD` and `PolynomialLCM` treat a power whose exponent is approximate and not integer-valued (`x^0.4616`, `x^(0.5 + 0.2 I)`, `E^(0.5 x)`, an arbitrary-precision exponent) as an indeterminate: it is never rationalised and comes back as written. So `Together[x^0.4616]` is `x^0.4616` (it was the exact `x^(577/1250)`), `Together[x^0.4616 + 1/x]` is `(1 + x^1.4616)/x`, and the result is numericalised only when an inexact coefficient sits outside such powers (`Together[1.5 x^0.3 + 1/x]` is `(0.5 (2.0 + 3.0 x^1.3))/x`). A 60-digit exponent such as `x^1.515...`60` no longer becomes a rational with a 60-digit denominator, which the exact core worked over until the caller timed out. An integer-valued exponent (`x^2.0`) is still a polynomial power: `Cancel[(x^2.0 - 1)/(x - 1)]` is `1.0 + x`. `Series`, `Limit` and `Simplify` keep rationalising the exponent, since they work in the power's variable.
- **Threading** (v0.6139). `Together`, `Cancel`, `Apart`, `Factor`, `FactorTerms`, `Expand`, `ExpandNumerator` and `ExpandDenominator` thread into a `Rule`, a relation (`Equal`, `Less`, ..., with `Inequality`'s operator slots kept) and a logical connective (`And`, `Or`, `Not`, `Xor`, `Implies`), as the reference does. So `Factor[x -> a^2 - 1]` is `x -> (-1 + a) (1 + a)`, and `Factor[Together[{m -> (3 a + 3 a z)/(8 n^2)}]]` is `{m -> (3 a (1 + z))/(8 n^2)}`. FeynCalc's `Factor2` relies on this, over `FCMatchSolve`'s rules. `RuleDelayed` is not threaded. The inner calls run at the caller's builtin depth, as Listable threading does, so a user-level call keeps its user-level form.
- **Integer content of a polynomial** (v0.6139). At user level, a sum with no denominator has its integer content pulled out, as in the reference: `Together[2 a + 2 b]` is `2 (a + b)`, `Together[2 - 2 x]` is `-2 (-1 + x)`, while `Together[-a - b]` and `Together[x (1 + x) + 2 x]` (`3 x + x^2`) are unchanged.
- **User level** (v0.6137). The factored answer form (denominator a product
  of its gcd-free basis, content in front) is given to a call the user makes;
  a call from inside another builtin gets the expanded form its callers were
  written against. Code runners count as the user's level: besides
  `Module`/`Map`/`Table`/..., now `Get` (a script), `ToExpression`,
  `CheckAbort`, `AbortProtect` and `WithCleanup`, so a package or test driver
  read with `Get` sees the same `Together` as the REPL.
- **The integer part of a power of a sign-flipped base** (v0.6146). `B^(k + s)`, with `k` a negative integer, `s` symbolic and `B` a base whose normal form is a negated associate (`b - a`, `1 - x`, `-x`, `2 - 2 x`), has its integer part join the fraction in normal form, and `B^s` stays as written: `Together[(b - a)^(-1 + n)]` is `-((-a + b)^n/(a - b))`, `Together[(b - a)^(-1 + n) + 1]` is `(a - b - (-a + b)^n)/(a - b)`, `Together[(2 - 2 x)^(-1 + n)]` is `-1/2 (2 - 2 x)^n/(-1 + x)`, as in the reference. A base already in normal form (`a + b`, `a - b`, `-1 + x`) keeps the power whole. A positive integer part stays (the reference gives `-((a - b) (-a + b)^n)` for `(b - a)^(1 + n)`).
- **A sum's symbolic power is one factor** (v0.6146). `(c + d)^n` used to be multiplied into the other denominator factors: `Together[1/((a - b) (c + d)^n)]` was `1/(a (c + d)^n - b (c + d)^n)`. Every power with a symbolic exponent now goes over the exponent generators, and at user level the factored engine's answer is taken.
- **A rational exponent with a large denominator.** `x^(p/q)` is a generator `g` with relation `g^q - x`; that power is now raised by repeated squaring, not `q` multiplications, so `Together[x^(1 + 2^-40)]` returns at once (it hung), as does an inexact exponent at `WorkingPrecision` (`1.515`60` is read as `p/2^52`), which had hung `NIntegrate[x^a Exp[-x] Sin[x], {x, 0, Infinity}, WorkingPrecision -> 60]` at such an `a`.
- **Powers whose exponents differ by an integer** (v0.6122). When two powers of one base have exponents that differ by a nonzero integer, `Together` and `Cancel` read them as `Factor` does: `b^(n + k t)` is `b^n (b^t)^k`. So `Together[2 x^(-2 e) - 2 x x^(-1 - 2 e)]` is `0` and `Together[2^n + 2^(n + 1)]` is `3 2^n`. The result is kept only if it is strictly smaller than the result with each power taken as an opaque atom, so `Cancel[x^(n - 1)/(1 + x^n)]` is returned unchanged, as in the reference.
- **Factored rational-function engine** (v0.6072, `src/poly/ratfun.c`). Over Q
  in symbols and transcendental kernels, a sum of fractions is combined
  natively: each term is reduced on its own, the denominator factors of all the
  terms are split into monomial and squarefree parts, a gcd-free basis of them
  gives the least common denominator, the numerator is expanded once
  (a product tree when the denominators are disjoint), and one gcd against the
  squarefree denominator settles whether anything cancels. A sum with a single
  fractional term needs no gcd at all, which is what makes deeply nested
  fractions cheap. `E^(k u)` kernels are powers of one generator `g = E^u`
  oriented positively, so `Together[1 + E^(-x)]` is `E^(-x) (1 + E^x)`.
  `Sin`/`Cos`/`Sinh`/`Cosh` atoms and `Derivative[n][f][x]` are kernels too
  (see Cancel), with the answer in the same factored form as for symbols:
  `Together[1/(Sin[x] - Cos[x]) - 1/(Sin[x] + Cos[x])]` is
  `-2 Cos[x]/((Cos[x] - Sin[x]) (Cos[x] + Sin[x]))`. Deriving the polar form
  of `y'' = x^3 + y^3 + y'^3` (`Factor[Numerator[Together[...]]]` in `rho[p]`,
  `Sin[p]`, `Cos[p]`, `rho'[p]`, `rho''[p]`) went from 3.9 ms to 1.2 ms;
  `Together` alone from 3.2 ms to 0.31 ms.
  Before → after on the shootout corpus (`benchmarks/98-rational-shootout`):
  200 linear summands 11.9 → 10.0 ms, nested depth 32 0.39 → 0.19 ms, 16
  multivariate summands 136 → 91 ms, 17 Gaussian summands 44 → 0.48 ms.
- **Kernels of the variable beside the variable** (v0.6934). The FLINT gcd and exact
  division abstract each kernel to a private symbol; that is sound whether or not the
  kernels are independent (only how much cancels depends on it). A kernel was refused
  when its argument held one of the polynomial's variables (`Sin[x^2]` beside `x`), so
  such a gcd fell back to the classical engine, which ran past 10 s on the 6-term
  combined residual of `D[F, x] - f` for an integrand in `Sec[x^2]`, `Tan[x^2]` and
  `E^(x^2)`. Only an algebraic kernel (`Root`, `Surd`, `CubeRoot`, `AlgebraicNumber`)
  whose arguments mention a variable is refused now, since it satisfies a polynomial
  relation in that variable; that `Together` takes 0.6 ms, and `Simplify` of the residual
  went from a 20 s timeout to `0` in 11 ms.
- **Factored output form** (v0.6073). A call made at user level (the REPL, a
  script, or inside `Module`/`Map`/`Table`/`If` and the other scoping and
  functional heads) keeps the denominator as a product of its gcd-free basis
  factors, with the numeric content in front:
  `Together[1/(2 x - 2) + 1/(3 x + 3)]` is `(1 + 5 x)/(6 (-1 + x) (1 + x))`.
  `Cancel` keeps factors the same way, and each `Apart` coefficient is one
  fraction over a factored denominator. A call from inside another builtin
  (Simplify, Integrate, Sum, ...) gets the expanded form, numerator over
  expanded denominator, that its caller reads. `MATHILDA_TOGETHER_FORM=factored`
  or `=expanded` forces one form everywhere. The level is tracked by an
  evaluator counter of nested builtin calls that skips heads marked
  `eval_transparent` (`src/core.c`). The higher-order and pattern heads that
  run user code (`SelectFirst`, `AnyTrue`/`AllTrue`/`NoneTrue`, `FirstCase`,
  `FirstPosition`, `TakeWhile`, `LengthWhile`, `Cases`, `DeleteCases`, `Count`,
  `Position`, `MemberQ`, `FreeQ`, `MatchQ`, `Pick`, `Sort`/`SortBy`,
  `GroupBy`, `GatherBy`, `Split`/`SplitBy`, `ReplacePart`, ...) are marked
  too, so a `Together` in their predicate answers as at top level.
- **`Modulus -> p`** (v0.6072) combines and cancels over the integers modulo a
  prime `p` (dense `fmpz_mod_poly` for one variable, `fmpz_mod_mpoly`
  otherwise): `Together[1/(x - 1) + 1/(x + 1), Modulus -> 3]` is
  `(2 x)/((1 + x) (2 + x))`. Messages as for `Cancel`. In one variable the
  factored form (v0.6076) is the factored form over Q, modulo `p`:
  - the denominator is written over a gcd-free basis of the pieces as written,
    refined by the gcd that cancelled, with no factorisation. Each basis
    element is monic, and an element a split produced is made squarefree;
  - the numerator is monic with the constant in front:
    `Together[3/(2 x + 1) + 1/(x - 1)^2, Modulus -> 7]` is
    `5 (6 + x + x^2)/((4 + x) (6 + x)^2)`;
  - a number gives its residue: `Together[9, Modulus -> 7]` is `2`, and `1/7`
    modulo 7 is left as written.

  Several variables still factor the denominator modulo `p`.
- **A sum with no denominators is combined too** (v0.6050, issue #113).
  The numerator of a denominator-free sum is expanded, so like terms with
  different coefficient forms cancel over any kernel, not only over symbols:
  `Together[(-a - b) f[c] + (a + b) f[c]]` and the `c.d` / `Sin[c]` forms are
  `0`, and `Together[(a + b) f[c] - a f[c]]` is `b f[c]`.
- Makes a sum of terms into a single rational function.
- Never descends into held parts (`HoldForm[x]`, `Hold[...]`, any position its
  head holds): `Together[f[HoldForm[iso[1]]]]` is unchanged even when `iso[1]`
  has a value (v0.586).
- **Value-preserving on every kernel** (2026-10-17). Transcendental kernels are
  replaced by fresh generators only OUTSIDE variable-binding operators: an
  unevaluated `Integrate`/`D`/`Sum`/`Product`/`Limit`/`Series`, a `Function`, an
  `Inactive[op][...]` form or a `Hold` wrapper is an opaque atom (previously
  `Together[E^Cos[x] Integrate[E^-Cos[x], x]]` returned `x`, the generator having been
  substituted into the integrand and re-integrated). `Log[...]` arguments are never
  rewritten: `Together[Log[x^2] + 1/x]` is `(1 + x Log[x^2])/x`, not `2 Log[x]` (false
  for `x < 0`), and `Log[-w]` is not split into `I Pi + Log[w]` — matching the reference.
  The same holds for `Cancel` and `Factor`.
- **Indexed variables are ordinary variables** (v0.6017). `x[3]`, and any
  inert user head whose arguments are atoms or such nodes (`Momentum[p]`,
  `Pair[Momentum[p], Momentum[q]]`), is one polynomial variable on the FLINT
  path, exactly like a symbol. So `Together[1/(1 - x[1]) - 1/(1 + x[1])]` is
  `-(2 x[1])/(-1 + x[1]^2)`, the form the same fraction gets over `x1`.
  Before, any `x[i]` sent the whole expression to the classical multivariate
  Euclid: a rational function in `x[1..7]` took ~29 s and now takes ~0.02 s.
  The same applies to `Cancel`.
- **Function arguments and symbolic exponents are opaque** (v0.6021), as in
  the reference. Together combines only through `Plus`, `Times` and `Power`
  with a rational exponent, so `Together[Gamma[2 - D/2]]`,
  `Together[f[1/a + 1/b]]`, `Together[Abs[1/a + 1/b]]`,
  `Together[x^(1/a + 1/b)]` and `Together[(1/a + 1/b)^n]` are unchanged.
  `Together[Sqrt[1/a + 1/b]]` is still `Sqrt[(a + b)/(a b)]`. The argument
  used to be rewritten as well (`Gamma[1/2 (4 - D)]`), and it then no longer
  matched the same kernel written elsewhere. That broke FeynCalc's
  `FCFeynmanPrepare`. Together threads over `List`, `Equal`, `Unequal`, the
  inequalities, `And`, `Or`, `Not`, `Rule` and `RuleDelayed`:
  `Together[1/a + 1/b -> 1/c]` is `(a + b)/(a b) -> 1/c`.
- Computes lowest common multiples (LCM) of denominators securely without unconditionally destroying pre-factored bases unnecessarily.
- Handles a single symbolic base appearing with rational fractional exponents (e.g. `y^(1/3)`, `y^(2/3)`, `y^(73/24)`) by treating it as an algebraic generator: substitutes `y -> g^m` where `m` is the LCM of denominators, runs the polynomial pipeline in `g`, then substitutes back.
- **Option `Extension -> alpha`** (Phase 0 of the Integrate plan) combines into a single fraction with the standard combiner, then runs `Cancel[..., Extension -> alpha]` on the result so algebraic-coefficient cancellations fire. Effective on simple inputs like `1/(x - Sqrt[2]) + 1/(x + Sqrt[2])`, which collapses to `(2 x)/(x^2 - 2)`. Inputs whose summands themselves carry algebraic-coefficient denominators are deferred to Phase 0.5 (which will plumb `Extension` through `PolynomialLCM` / `PolynomialQuotient` / `together_recursive`).
- **Option `Extension -> Automatic` with polynomial radicands** (Phase E, 2026-05-25): when the input contains exactly one distinct radical `Sqrt[poly]` or `Power[poly, 1/q]` whose radicand is a polynomial in free symbols (e.g. `Sqrt[p+q]`, `Power[1+x^2, 1/3]`), `qa_cancel_with_poly_radical` substitutes the radical with a fresh symbol `S`, runs `Together`, reduces the numerator and denominator modulo `S^q - poly` via `PolynomialRemainder`, optionally rationalises via `PolynomialExtendedGCD` (when it shrinks the result), and substitutes back. Sample collapses: `Together[1/(x - Sqrt[p+q]) + 1/(x + Sqrt[p+q]), Extension -> Automatic]` returns `(2 x)/(-p - q + x^2)`; `Cancel[(x^2 - (p+q))/(x - Sqrt[p+q]), Extension -> Automatic]` returns `Sqrt[p+q] + x`. Multi-radical inputs (Cardano-style conjugate pairs) are rejected; the deeper limitation is documented in `docs/spec/changelog/2026-05-25.md`.
- **Native `AlgebraicNumber`-coefficient path.** Same K(x) reduction as `Cancel` above, applied after combining the sum of fractions over a common denominator: a sum whose coefficients are `AlgebraicNumber[θ, {..}]` over one number field is combined and reduced natively over the antic number-field ring, value-equal to the generic path and fully reduced; declines on the multivariate case.

```mathematica
In[1]:= Together[a/b + c/d]
Out[1]= (b c + a d)/(b d)

In[2]:= Together[x^2/(x^2 - 1) + x/(x^2 - 1)]
Out[2]= x/(-1 + x)

In[3]:= Together[1/x + 1/(x + 1) + 1/(x + 2) + 1/(x + 3)]
Out[3]= (6 + 22 x + 18 x^2 + 4 x^3)/(6 x + 11 x^2 + 6 x^3 + x^4)

In[4]:= Together[x^2/(x - y) - x y/(x - y)]
Out[4]= x

In[5]:= Together[y^(5/8)*(y^(19/8) - y^(73/24)/(y^(2/3) - 1/y^(1/3)))]
Out[5]= -y^3/(-1 + y)

In[6]:= Together[1/(x - Sqrt[2]) + 1/(x + Sqrt[2]), Extension -> Sqrt[2]]
Out[6]= (2 x)/(-2 + x^2)

In[7]:= Together[1/(x - k^(1/3)) + 1/(x + k^(1/3))]
Out[7]= -(2 x)/(k^(2/3) - x^2)
```

- **Cube-and-higher-root towers** (2026-07-04): a `Plus` of fractions over
  radicals `Power[base, p/q]` of any index `q ≥ 2` whose radicand carries a free
  symbol (e.g. `k^(1/3)`) is combined over a common denominator via FLINT
  (`flint_algebraic_field_together`), with the radicals treated as free kernels —
  reference-faithful: radicals stay in the denominator, no rationalisation. This
  generalises the sqrt-only combiner to any index. The same path serves `Cancel`;
  single-fraction relation-dependent cancellations (`(x^3-k)/(x-k^(1/3))`) still
  go through the relation-aware GCD path.
- **Nested constant radicals among the coefficients** (v0.6507,
  `src/poly/algfield.c`). A radical `b^(p/q)` whose base `b` is a constant
  algebraic number that is not rational (`q = Sqrt[3/4 - 1/Sqrt[2]]`,
  `Sqrt[1 + Sqrt[2]]`, `(1 + I Sqrt[3])^(1/3)`) defeated the generator model: its relation
  has algebraic coefficients and may be reducible (`q = 1/Sqrt[2] - 1/2`), and the
  gcds over the atoms `I`, `Sqrt[2]`, `q`, `q^3` swelled without bound. Such an
  input is now read in one of two ways, the same for `Cancel`:
  - *By default* the fast exact paths run first, as before. If they all decline,
    then before the classical fallback each such radical's base takes its Together
    form. A radicand that combines to a radical monomial
    (`-1/(9 2^(2/3)) + 2/9 2^(1/3) = 1/(3 2^(2/3))`) is then not nested and the
    classical path takes it as before. Each remaining nested radical is an opaque
    generator `g = b^(1/m)`: the combination runs with `g` a fresh symbol, and
    numerator and denominator are reduced modulo `g^m - b`. There is no denesting
    and no rationalisation, as in the reference: `Together[1/(x - q) + 1/(x + q)]` is
    `(8 Sqrt[2] x)/(4 - 3 Sqrt[2] + 4 Sqrt[2] x^2)`, and
    `Together[(x^2 - q^2)/(x - q)]` is unchanged.
  - *With `Extension -> Automatic`* the computation runs over the number field `K`
    of the coefficients. Every atom becomes an element of `K` (one FLINT qqbar
    primitive element), the combination and the gcd run over `K`, and each
    coefficient of the answer is written over a basis of radical monomials in the
    atoms, simplest atoms first. An atom that lies in the field of simpler ones
    adds nothing to that basis, so a nested radical is denested exactly when the
    field allows it. The denominator is monic over `K` and the rational content is
    cleared. `Together[(x^2 - q^2)/(x - q), Extension -> Automatic]` is
    `(-1 + Sqrt[2] + 2 x)/2`, `Together[1/(x - q) - 1/(x - 1/Sqrt[2] + 1/2),
    Extension -> Automatic]` is `0`, and the non-denestable
    `Together[(x^2 - 1 - Sqrt[2])/(x - Sqrt[1 + Sqrt[2]]), Extension -> Automatic]`
    is `Sqrt[1 + Sqrt[2]] + x`.
  - The input that exposed this (4639 leaves over `Q(I, Sqrt[2], q)`, from issue
    #133, `tasks/polygcd_together_deficiencies/`) ran past 20 s in `Together`,
    `Cancel` and `Simplify`. Now `Together[e, Extension -> Automatic]` is
    `1 + Sqrt[2] x` in 9 ms, the default `Together[e]` takes 0.09 s (an
    equal-valued LeafCount-163 form over `Sqrt[2]`, `q` and `I`), and `Simplify[e]`
    is `1 + Sqrt[2] x` in 0.08 s.
  - Why the default keeps the nested radical: the reference's default `Together` of
    that input keeps one (`(7 - 5 Sqrt[2] - 10 x + 7 Sqrt[2] x)/(Sqrt[3 - 2 Sqrt[2]]
    (-3 + 2 Sqrt[2]))`), and so do Maxima's `ratsimp` and FriCAS's `normalize`.
    With `Extension -> Automatic` the reference's answer has no nested radical.
  - Under `Extension -> Automatic` the field computation runs first; if it
    declines (another kernel such as `Sin[x]`, a field of degree above 32), the
    former extension paths run.
  - The new work is gated on one linear walk for such a radical. Inputs without
    one take their former paths, and so does a default call with no symbolic
    variable (numbers and numeric kernels such as `EllipticK[1/2 (7 - 3 Sqrt[5])]`
    only), which the numeric-constant guards already leave as written.
- **`Extension -> Automatic` over roots of unity and dependent radicals.** The
  generator model of the other paths gives each radicand `r` one generator
  `r^(1/Q)` with the relation `g^Q - r`, and `I` the relation `I^2 + 1`, and
  treats different generators as independent. That is a field only when the
  product of the relation degrees is the degree of the field the atoms generate.
  It is not for a root of unity of odd order part (`(-1)^(1/3)` satisfies
  `g^3 + 1 = (g + 1)(g^2 - g + 1)`, so `1 - (-1)^(1/3) + (-1)^(2/3)` was a zero
  divisor there and came back unchanged) nor for atoms in each other's fields
  (`I`, `Sqrt[3]`, `(-1)^(1/3)`). Such input now runs over the number field of
  its atoms, like a nested radical, and the answer is written over the atoms:
  `Together[(-1)^(2/3) - (-1)^(1/3) + 1, Extension -> Automatic]` and
  `Together[I Sqrt[3] - 2 (-1)^(1/3) + 1, Extension -> Automatic]` are `0`,
  `Cancel[(t^2 - t + 1)/(t - (-1)^(1/3)), Extension -> Automatic]` is
  `-1 + (-1)^(1/3) + t`, and the two roots `Solve` gives for `t^2 - t + 1` combine
  to `(-1 + 2 t)/(1 - t + t^2)`.
- **`Extension -> Automatic` over `Q(vars)(Sqrt[b])`, `b` a polynomial.** A
  square root of one non-constant polynomial radicand that is not a bare symbol
  (the Hessian roots `(1 + k +- Sqrt[-3 + 6 k - 3 k^2])/(2 - 2 k + 2 k^2)` of
  `t (1 - t)(1 - k t)`) is algebraic over `Q(vars)`, and the field is
  `Q(vars)[s]/(s^2 - b)` whenever the squarefree part of `b` is not a square. Its
  elements have the canonical form `A + B Sqrt[b]`, `A` and `B` in lowest terms
  over `Q(vars)`: the input is combined with `s` a fresh symbol, reduced modulo
  `s^2 - b`, and the conjugate of the denominator is multiplied through. The
  answer is the shorter of `A + B Sqrt[b]` as one fraction and `1/(A' + B'
  Sqrt[b])` from the reciprocal, so `1/(x + Sqrt[p + q])` stays as written while
  `Cancel[(x - Sqrt[1 + k^2])/(x^2 - 1 - k^2), Extension -> Automatic]` is
  `1/(Sqrt[1 + k^2] + x)`. Single Cancel calls on the Mobius pull-back of a Goursat
  integrand by those roots went from 7-20 s (over 60 s for `Sqrt[k^3 + 1]`) to
  10-60 ms. A square radicand (`Sqrt[(k - 1)^2]`), and a constant squarefree part
  beside other constant algebraic numbers, are left to the other paths.
- **Common field of radicals and roots of unity.** The field the extension
  engines build for a set of atoms that are radicals of rationals and roots of
  unity is now an exact product-algebra construction (exact linear algebra in the
  product basis of `Q(zeta_N)` and the prime radicals), not the qqbar
  primitive-element search. Over `Q(I, Sqrt[3], 2^(1/3))` the first `Together`
  or `Cancel` on a new field fell from 1.5-5 s to about 0.1 s.

**Wave 5 (2026-11).** Wrong argument counts give `Together::argx` / `::nonopt`.

## RootReduce

Canonicalises an algebraic expression. `RootReduce` dispatches between two
rigorous FLINT engines by the shape of the input:

- `RootReduce[expr]`
- `RootReduce[expr, Method -> "Automatic" | "Recursive" | "NumberField"]`

**Constant algebraic numbers** (no free symbol) — integers, rationals, radicals,
roots of unity, the imaginary unit and `Root[]` objects combined by `+,-,*,/,^`
— are canonicalised via FLINT `qqbar` (`src/poly/flint_qqbar.c`) to a single
representative: a **rational number**, a **quadratic radical expression**, or a
`Root[Function[minpoly&], k]` object (degree ≥ 3). Fractional powers use the
**principal branch** (via `qqbar_root_ui`, argument in `(-π/n, π/n]`), matching
the reference's `Power` and Mathilda's numeric `N[]`; the `Root` index `k` follows
Mathilda's own canonical order (real roots ascending first, then non-real roots
by `Re` ascending, `|Im|` ascending, the negative-`Im` member of a conjugate pair
first) so that `N[Root[minpoly, k]]` re-derives the reduced value exactly.

**Algebraic functions** over a tower `Q(params)(radicals)` — radicals whose
radicand carries a free variable (e.g. the Goursat `k^(1/3)` towers) — have
their denominator **rationalised** by `flint_algebraic_field_canonical`
(`src/poly/flint_bridge.c`): the tower is a finite-dimensional `Q(params)`-vector
space, multiplication by the denominator is a linear map (products reduced modulo
the generators' minimal-polynomial ideal via `fmpz_mpoly_divrem_ideal`), and
inverting it with a solve over `Q(params)` (`gr_mat` over `fmpz_mpoly_q`)
rationalises the denominator to `Norm_{K/Q(params)}(D)`. No numeric zero oracle.
The field is prepared so the solve stays small and general (v0.6117):
- A **bare-symbol radicand** (`x^(1/6)`, `Sqrt[x]`, `a^(14/3)`) is eliminated:
  `x -> t^L` (L the lcm of its indices) with `t` a transcendental parameter. This is
  exact on every branch, since `(x^(1/L))^k = x^(k/L)` for integer k, and costs no
  basis dimension.
- **Nested radicands** (`(b + a Sqrt[x])^(1/3)`, `Sqrt[1 + Sqrt[1 + x^2]]`) are
  written in the inner generators. The generators are ordered outer-first as the
  leading LEX variables, so the triangular relations remain a Groebner basis.
- A **rational radicand** `N/D` (D free of generators) rescales its generator to
  `D N/D^(1/Q)`, whose relation is monic.
- **Radicand factors of the rationalised denominator are absorbed** back into the
  radicals, so `y^3/(1+x^4)` reads back as `1/(1 + x^4)^(1/4)`.
- Example: `RootReduce[D[Integrate[x^(4/3)/(a Sqrt[x] + b)^(2/3), x], x]]` is
  `x^(4/3)/(b + a Sqrt[x])^(2/3)`.
- Non-identities stay non-zero: `Sqrt[x y] - Sqrt[x] Sqrt[y]` and `Sqrt[x^2] - x`.

**Polynomials / rational functions with algebraic-number coefficients** — when
the input is not itself a constant algebraic number nor a variable-radicand
tower, `RootReduce` threads over its structure and canonicalises each **maximal
constant-algebraic subexpression** (i.e. each coefficient) via `qqbar`, leaving
the free-variable structure intact. A coefficient that is a genuine algebraic
zero (e.g. `Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]`) reduces to `0` and its
monomial drops out; a non-vanishing algebraic coefficient (e.g. `Sqrt[8]`) is
canonicalised in place. Purely symbolic coefficients and the variable structure
are preserved — `RootReduce` does no plain polynomial cancellation (that is
`Cancel`'s job).

**Features**:
- `Protected`, `Listable`. Threads over lists, over equations, inequalities and
  logic functions (`Equal`, `Unequal`, `Less`, `And`, ...), and over an
  (immediate) `Rule` — so `Solve[...] // RootReduce` reduces the right-hand side
  of each `u -> value` entry the same way `Reduce[...] // RootReduce` reduces
  each `u == value`, leaving the free-variable left-hand side intact. For
  (in)equalities of constant algebraic numbers it decides the relation exactly
  via `qqbar`. A `Rule` whose left-hand side is the option name `Method` is a
  trailing option; any other symbol left-hand side (e.g. `u -> value`) is a
  positional argument threaded over, not an option.
- `Method`: `"Recursive"`/`"Automatic"` fold `qqbar` arithmetic bottom-up;
  `"NumberField"` re-expresses the value through a single primitive element of a
  common number field (`qqbar_express_in_field`). All three yield the identical
  canonical result. A `Root[]` object of degree ≤ 2 (or degree 1) auto-reduces
  to a quadratic radical / rational.
- One positional argument is required; other arg counts emit `RootReduce::argx`.
  An unknown `Method` emits `RootReduce::mtd`. Idempotent.

```mathematica
In[1]:= RootReduce[Sqrt[2] + Sqrt[3]]
Out[1]= Root[1 - 10 #1^2 + #1^4 &, 4]

In[2]:= RootReduce[(Sqrt[18] + Sqrt[27]) / Sqrt[5 + 2 Sqrt[6]]]
Out[2]= 3

In[3]:= RootReduce[1/(1 + Sqrt[2])]
Out[3]= -1 + Sqrt[2]

In[4]:= RootReduce[1/(1 + 2^(1/3) + 2^(2/3))]
Out[4]= Root[-1 + 3 #1 + 3 #1^2 + #1^3 &, 1]

In[5]:= RootReduce[Sqrt[2] + Sqrt[3] + Sqrt[5] ==
          Sqrt[10 + 2 Sqrt[15] + 4 Sqrt[4 + Sqrt[15]]]]
Out[5]= True

In[6]:= RootReduce[1/(1 + k^(1/3))]        (* parametric tower *)
Out[6]= (1 - k^(1/3) + k^(2/3)) / (1 + k)

In[7]:= RootReduce[(Sqrt[2] + Sqrt[3] - Sqrt[5 + 2 Sqrt[6]]) x^2 + x + 1]
Out[7]= 1 + x                              (* vanishing coefficient dropped *)

In[8]:= RootReduce[a x^2 + Sqrt[8] x]      (* thread over coefficients *)
Out[8]= 2 Sqrt[2] x + a x^2

In[9]:= RootReduce[{u -> Sqrt[8], v -> 1/(1 + Sqrt[2])}]   (* thread over Solve rules *)
Out[9]= {u -> 2 Sqrt[2], v -> -1 + Sqrt[2]}
```

## RootApproximant

Recognises an approximate number as an algebraic number.

- `RootApproximant[x]` — the algebraic number whose agreement with `x` most
  exceeds the size of its minimal polynomial; when no candidate beats
  coincidence, the simplest rational that reproduces `x` to its full precision.
- `RootApproximant[x, n]` — the same, restricted to degree at most `n`.
- `RootApproximant[x, Method -> {"DegreeCost" -> c}]` — add `c` bits of cost
  per unit of degree, which favours lower-degree answers.

The answer is in the canonical form `RootReduce` produces: a rational, a
quadratic radical expression, or `Root[Function[minpoly], k]` (degree ≥ 3)
with the kernel's root order. Implementation: `src/poly/rootapproximant.c`
(the file header carries the derivation and the measurements).

**Candidates.** Let `p` be the precision of `x` in bits (53 for a machine
number), `W ≥ p` the width of its mantissa (an MPFR value carries 16 guard
bits) and `tol = 2^-(p - 4 - p/8)` the relative tolerance a candidate must meet.
1. Normalise: `w = x`, or `1/x` when `|x| < 1` (the reversed polynomial has the
   same coefficients); `|w| ≥ 32` is scaled into `[1, 2)` by an exact power of
   two. Both maps preserve relative error and are undone exactly.
2. Degree 1 (real `x`): every continued-fraction convergent of `x` in the
   tolerance ball (the best rational approximations).
3. Degrees 2, 3, …, 8, 10, 12, 16, 20, 24, 32, 40, 48, 64, …: FLINT's L²
   reduction (`fmpz_lll`) of the rows `e_i | round(2^s Re w^i) | round(2^s Im w^i)`
   with `s = W - 2 - D log2|w|`. The first reduced row is factored; an
   irreducible factor with exactly one root in the tolerance ball around `w`
   (certified by FLINT's Krawczyk test) becomes an exact `qqbar`. A degree-D
   search also finds every lower-degree number, which is why the geometric
   schedule loses nothing.

**Selection: significance, not degree order.** For a candidate of degree `D`
with minimal polynomial `Σ c_i t^i`:
- agreement `A = -log2(|a - x|/|x|)`, capped at `p`;
- description `B = Σ log2(1 + |c_i|)`;
- `score = dims·A - B - DegreeCost·D - T(D)`, with `dims` = 1 for real `x`, 2
  for complex (a complex coincidence must match two coordinates).

A candidate is acceptable when `score ≥ 0`; the highest score wins, the lower
degree on a tie. The excess `dims·A - B` measures significance because there
are about `2^B` polynomials of description `B`, so by Dirichlet's pigeonhole
some of them come within `2^-B` of any `x`: a coincidence has `A ≈ B`. The
threshold `T(D)` is the chance level of that excess plus its spread and a
4-bit margin:
- `T(1) = 1.5 + log2(#convergents in the ball) + 2√2 + 4` — a convergent's
  excess is `log2` of the next partial quotient (Gauss–Kuzmin; mean 1.5 bits);
- `T(D) = slope·D + 2√(D+1) + 4`, slope 3 (real) or 3.5 (complex) — the
  measured chance excess of a reduced lattice vector grows ≈ 2.5 bits (real),
  2.9 bits (complex) per degree.

When nothing is acceptable the answer is the **plain rational**: the simplest
rational (Gaussian rational for complex `x`) within `|x|·2^-p`, so
`N[RootApproximant[x]] === x` for a machine number. The degree scan stops early
once no later degree could outscore the accepted candidate. The default degree
limit is `W/6` clamped to `[2, 64]` (8 at machine precision, 19 at 30 digits,
60 at 100 digits).

What this recognises at machine precision: every quadratic with coefficients
of up to 4 digits, every cubic with 2-digit coefficients, and about two in
three with 3-digit coefficients. A 5- or 6-digit quadratic or a 4-digit cubic
(47–60 bits of description) cannot be told from the coincidences every 53-bit
number has, so it gets the plain rational there; at 30 digits it is
recovered. About 3.5% of random machine reals (1.3% at 30 digits, 2% of
random complex numbers) still receive a coincidental non-rational answer —
the price of the 4-digit quadratics, which sit at the 99th percentile of the
chance distribution.

**Features**:
- `Listable`, `Protected`. Lists (packed or not) thread element-wise.
- Exact `Integer`, `Rational` and exact Gaussian-rational input is returned
  unchanged. Other exact numeric input (`Pi`, `Sqrt[2]`, `Root[...]`,
  `AlgebraicNumber[...]`) is approximated at machine precision first, as the
  reference does, so an exact number of high degree or large height is not
  necessarily returned as itself.
- `0` and `0.` give `0`. Magnitudes such as `1.*^300` and `1.*^-300` give an
  exact rational that matches to the input's precision.
- Non-numeric input stays unevaluated. A degree bound that is not a positive
  integer emits `RootApproximant::intpm` and the call stays unevaluated.
  A non-real `x` with `n = 1` also stays unevaluated (no rational is close).
- The result is exact and symbolic, so there is no machine kernel, packed fast
  path or `Compile[]` lowering.
- **Deviation:** for a number with no significant description the reference
  can return a near-coincidental algebraic number; `RootApproximant[7.1947934857234, 2]`
  is `(44749 + Sqrt[2307366681])/12896` there (47.6 bits of description,
  agreeing to 52.2 of 53 bits — less excess than the reduced quadratic of a
  typical random double), while Mathilda returns the plain rational
  `137942876/19172597`. Given 30 digits of that quadratic, Mathilda recovers it.

```
In[1]:= RootApproximant[1.7320508075688772]
Out[1]= Sqrt[3]

In[2]:= RootApproximant[0.142857142857143]
Out[2]= 1/7

In[3]:= RootApproximant[N[1 + 3^(1/3), 40]]
Out[3]= Root[-4 + 3 #1 - 3 #1^2 + #1^3 &, 1]

In[4]:= RootApproximant[N[(1 - I Sqrt[7])/2]]
Out[4]= 1/2 (1 - I Sqrt[7])

In[5]:= RootApproximant[N[Sqrt[3] + Sqrt[7]], 4]
Out[5]= Root[16 - 20 #1^2 + #1^4 &, 4]

In[6]:= RootApproximant /@ {N[Sqrt[2] + Sqrt[3] + Sqrt[7]], N[Sqrt[2] + Sqrt[3] + Sqrt[7], 30]}
Out[6]= {Root[-596 - 369 #1 + 4 #1^2 - 4 #1^3 + 3 #1^4 &, 2],
         Root[400 - 1728 #1^2 + 536 #1^4 - 48 #1^6 + #1^8 &, 8]}

In[7]:= RootApproximant[7.1947934857234]       (* nothing significant: the plain rational *)
Out[7]= 137942876/19172597
```

## AlgebraicNumber

Represents an element of a rational extension field in the power basis of a
generator.

- `AlgebraicNumber[theta, {c0, c1, ..., cn}]` — the algebraic number
  `c0 + c1 theta + ... + cn theta^n` in the field `Q(theta)`.

The generator `theta` may be given as a rational, a radical, a `Root` object, or
another `AlgebraicNumber`; the coefficients `ci` must be integers or rationals.
The object is automatically reduced so that `theta` is an **algebraic integer**
and the coefficient list has length equal to the degree of the minimal
polynomial of `theta` (short lists are zero-padded, over-length lists fold
modulo the minimal polynomial). Objects that represent a rational number reduce
to explicit rational form. `AlgebraicNumber` carries `{NHoldAll, Protected}` and
is treated as a numeric quantity: `N` gives its value to any precision,
`RootReduce` converts it to a `Root` object, and `Re`, `Im`, `Abs`, `Round`,
`Less`, `Equal`, `NumericQ` operate on it. `AlgebraicNumber` objects in the same
field (same generator) are combined by `+`, `*`, `/`, and integer powers.

Backed by FLINT's `qqbar` engine; without FLINT the head is inert. `Re`/`Im`
return the object itself (or `0`) only for a real algebraic number.

```
In[1]:= AlgebraicNumber[Root[#^3 + # + 1 &, 3], {1, 2, 1}]
Out[1]= AlgebraicNumber[Root[1 + #1 + #1^3 &, 3], {1, 2, 1}]

In[2]:= 1 + %^2
Out[2]= AlgebraicNumber[Root[1 + #1 + #1^3 &, 3], {-2, -1, 5}]

In[3]:= AlgebraicNumber[(1 + I)/2, {1, 3}]            (* generator -> algebraic integer *)
Out[3]= AlgebraicNumber[1 + I, {1, 3/2}]

In[4]:= AlgebraicNumber[3^(1/5), {1, 2, 1, 3, 3, 1}]  (* fold over the minimal polynomial *)
Out[4]= AlgebraicNumber[Root[-3 + #1^5 &, 1], {4, 2, 1, 3, 3}]

In[5]:= AlgebraicNumber[Sqrt[2], {1, 1/2}] + AlgebraicNumber[Sqrt[2], {1, 2}]
Out[5]= AlgebraicNumber[Sqrt[2], {2, 5/2}]

In[6]:= N[AlgebraicNumber[Sqrt[2] I, {1, -1}], 50]
Out[6]= 1.0000000000000000000000000000000000000000000000000 -
          1.4142135623730950488016887242096980785696718753769 I
```

## ToNumberField

Expresses algebraic numbers as `AlgebraicNumber` objects in a named or common
number field.

- `ToNumberField[a, theta]` — express `a` in `Q(theta)`; unevaluated if
  `a` is not in `Q(theta)`.
- `ToNumberField[{a1, ...}, theta]` — express each `ai` in `Q(theta)`.
- `ToNumberField[{a1, ...}]` (equivalently `..., Automatic`) — express the `ai`
  in a common extension field generated by a single algebraic number.
- `ToNumberField[{a1, ...}, All]` — as above, using the smallest common field.
- `ToNumberField[x]` — convert any algebraic number to an explicit
  `AlgebraicNumber` object.

The `ai` and `theta` may be rationals, radicals, `Root`, or `AlgebraicNumber`
objects. When `theta` is an algebraic integer the result is given in terms of
`AlgebraicNumber[theta, ...]`; when the field is `Q` the plain rational is
returned. Attribute: `Protected` (not `Listable` — the list form defines a
common field over the whole list). Backed by FLINT's `qqbar` engine. Membership
in the common field is tested at 64-bit working precision, escalating to
256/1024/4096 bits for a high-degree (> 6) compositum where 64 bits cannot
resolve membership — so a high-degree conjugate-root or nested-radical compositum
(e.g. `Q(√5, √(1+√5), √(1-√5))`, the splitting field of a quartic) constructs a
single generator instead of declining. The two-argument named-generator form
`ToNumberField[a, theta]` escalates precision at every degree (not only > 6), so a
low-degree `Root` field whose membership relation has large coefficients — e.g.
expressing `Root[x^5-x-1]` in `Q(Root[2869 x^5 + …])`, the same degree-5 field — is
no longer declined.

```
In[1]:= ToNumberField[Sqrt[2], 2^(1/4)]
Out[1]= AlgebraicNumber[Root[-2 + #1^4 &, 2], {0, 0, 1, 0}]

In[2]:= ToNumberField[2, 1/2]
Out[2]= 2

In[3]:= ToNumberField[{Sqrt[2], I}, All][[1, 1]]     (* primitive element of Q(Sqrt[2], I) *)
Out[3]= Root[9 - 2 #1^2 + #1^4 &, 4]

In[4]:= ToNumberField[Sqrt[Sqrt[2] + Sqrt[3]]]
Out[4]= AlgebraicNumber[Root[1 - 10 #1^4 + #1^8 &, 4], {0, 1, 0, 0, 0, 0, 0, 0}]
```

## AlgebraicNumberPolynomial

Recovers the defining polynomial stored inside an `AlgebraicNumber` object.

- `AlgebraicNumberPolynomial[a, x]` — for `a = AlgebraicNumber[theta, {c0, c1,
  ..., cn}]`, gives the polynomial `c0 + c1 x + c2 x^2 + ... + cn x^n`, from which
  `a` is recovered by the substitution `x -> theta`.

An integer or rational `a` is the constant polynomial and is returned unchanged
(`AlgebraicNumberPolynomial[2, x]` → `2`, `AlgebraicNumberPolynomial[1/2, x]` →
`1/2`). Any other argument stays unevaluated after the
`AlgebraicNumberPolynomial::naobj` message. `AlgebraicNumberPolynomial` carries
`{Listable, Protected}` and threads over lists in both arguments.

Because the coefficient vector is already held in the `AlgebraicNumber` object,
this is a purely structural read + polynomial build — no FLINT is required (the
head is usable without it, though only a FLINT build produces `AlgebraicNumber`
objects to feed it). The polynomial form makes same-generator algebraic-number
arithmetic explicit: adding two `AlgebraicNumberPolynomial` results, then
substituting the generator and `RootReduce`-ing, reproduces the sum of the
numbers.

```
In[1]:= AlgebraicNumberPolynomial[AlgebraicNumber[Sqrt[2] + Sqrt[3], {1, 2, 3, 4}], x]
Out[1]= 1 + 2 x + 3 x^2 + 4 x^3

In[2]:= AlgebraicNumberPolynomial[{2, AlgebraicNumber[Sqrt[2], {1, 2}]}, x]   (* threads *)
Out[2]= {2, 1 + 2 x}

In[3]:= a = AlgebraicNumber[Sqrt[2 + Sqrt[3]], {1, 2, 3, 4}];
        RootReduce[(AlgebraicNumberPolynomial[a, x] /. x -> Sqrt[2 + Sqrt[3]]) == a]
Out[3]= True
```

## NumberFieldIntegralBasis

**Audit wave 6.** The generator's expression is built once for the whole basis, and the
canonical Root order decides `|Im|` ties on rigorous enclosures and a conjugate pair without
an exact real-part proof: `NumberFieldIntegralBasis[2^(1/32)]` takes about 10 ms (it took over
two minutes).

Gives an integral basis for a number field generated by an algebraic number.

- `NumberFieldIntegralBasis[a]` — a list of algebraic integers generating the
  ring of integers `O_K` of the field `Q(a)` as a module over the integers.

The number of elements equals the degree `[Q(a) : Q]`, and the first element is
always `1`. Each element is returned as a canonical `AlgebraicNumber` object (or
a plain integer/rational), so it displays symbolically; apply `N` for the
numeric approximations shown below. `a` may be a rational, radical, `Root`, or
`AlgebraicNumber` object; when `Q(a) = Q` the basis is `{1}`.

The algebraic-integer generator `phi` of `Q(a)` is formed first (rescaling `a`
when it is not itself an algebraic integer), then the equation order `Z[phi]` is
enlarged to the maximal order `O_K` by **Round 2 (Pohst–Zassenhaus)** wherever it
is not already maximal, so the basis is correct for non-monogenic fields (e.g.
`Q(Sqrt[2] + Sqrt[3])`, or `Q(Sqrt[5])`, whose ring of integers is
`Z[(1+Sqrt[5])/2]`, not `Z[Sqrt[5]]`). The basis produced is not unique. The
head is left unevaluated (after a `NumberFieldIntegralBasis::nintbas` message)
when `a` is not a constant algebraic number, its degree exceeds the cap, or the
maximal order cannot be certified (a discriminant that will not factor, or a
prime too large for a single-word modulus).

Attributes: `{Listable, Protected}` — `NumberFieldIntegralBasis[{a1, ...}]`
threads to one basis per generator (each is its own field). Requires FLINT;
backed by the `qqbar` engine and the number-field maximal-order layer.

```
In[1]:= N[NumberFieldIntegralBasis[2^(1/3)]]           (* Q(2^(1/3)), monogenic *)
Out[1]= {1., 1.25992, 1.5874}

In[2]:= N[NumberFieldIntegralBasis[Sqrt[2] + Sqrt[3]]] (* Z[theta] not maximal *)
Out[2]= {1., 3.14626, 5.44949, 13.3706}

In[3]:= N[NumberFieldIntegralBasis[E^(I Pi/4)]]        (* Z[zeta_8] *)
Out[3]= {1., 0.707107 + 0.707107 I, 1. I, -0.707107 + 0.707107 I}

In[4]:= AlgebraicIntegerQ /@ NumberFieldIntegralBasis[E^(I Pi/4)]
Out[4]= {True, True, True, True}

In[5]:= N[NumberFieldIntegralBasis[{Sqrt[2], Sqrt[5]}]]  (* threads over lists *)
Out[5]= {{1., 1.41421}, {1., 1.61803}}
```

## AlgebraicIntegerQ

Tests whether a number is an algebraic integer.

- `AlgebraicIntegerQ[x]` — `True` if `x` is a root of a monic polynomial with
  integer coefficients, `False` otherwise.

Decided exactly (no numeric oracle): sums, products and positive (rational)
powers of integers, `I` and `GoldenRatio` are algebraic integers by ring
closure (`2^(1/k)` is a root of the monic `x^k - 2`), whatever their degree;
otherwise `x` is an algebraic integer iff its primitive integer minimal
polynomial is monic. When that minimal polynomial is past the exact engine's
degree cap (120) the call stays unevaluated -- it was answered `False`, so
`AlgebraicIntegerQ[2^(1/200)]` was wrong. Rational integers qualify;
non-integer rationals, non-algebraic quantities (e.g. `Pi`), symbols, and lists
do not (`AlgebraicIntegerQ` is `Protected`, not `Listable`, so a list yields
`False` — use `/@` to test elements). Requires FLINT; a `USE_FLINT=0` build
leaves the head unevaluated.

```
In[1]:= AlgebraicIntegerQ[Sqrt[2]]
Out[1]= True

In[2]:= AlgebraicIntegerQ[1/2]
Out[2]= False

In[3]:= AlgebraicIntegerQ[(1 + Sqrt[5])/2]
Out[3]= True

In[4]:= AlgebraicIntegerQ[2^(1/3)/2]
Out[4]= False
```

## AlgebraicNumberDenominator

**Audit wave 4.** A Root object with rational coefficients is read as the integer polynomial it is a multiple of.


Gives the denominator of an algebraic number.

- `AlgebraicNumberDenominator[a]` — the smallest positive integer `n` such that
  `n a` is an algebraic integer.

`a` may be a rational, a radical (`1/Sqrt[3]`, `1/Sqrt[Sqrt[2]+3]`,
`(1+3I)^(-1/3)`), a `Root` object, or an `AlgebraicNumber` object; an algebraic
integer has denominator `1`. Computed exactly from the minimal polynomial by a
per-prime valuation — **not** the raw leading coefficient of the minimal
polynomial, which over-counts (for `1/5 + Sqrt[2]`, whose primitive minimal
polynomial is `25 x^2 - 10 x - 49`, the leading coefficient is `25` but the
denominator is `5`). By construction `AlgebraicNumberDenominator[a] a` is always
an algebraic integer, and it is the canonical factor for writing `a = alpha / n`
with `alpha = n a` an algebraic integer (`alpha = n ToNumberField[a, theta]`).

Attributes `{Listable, Protected}` — `AlgebraicNumberDenominator[{a1, ...}]`
threads to one denominator per element. A non-algebraic argument emits
`AlgebraicNumberDenominator::nalg` and stays unevaluated. Requires FLINT; a
`USE_FLINT=0` build leaves the head unevaluated.

```
In[1]:= AlgebraicNumberDenominator[1/Sqrt[3]]
Out[1]= 3

In[2]:= AlgebraicNumberDenominator[(1 + Sqrt[5])/2]
Out[2]= 1

In[3]:= AlgebraicNumberDenominator[AlgebraicNumber[Sqrt[2], {1/5, 1}]]
Out[3]= 5

In[4]:= AlgebraicNumberDenominator[{Sqrt[2], 1/Sqrt[2], 1/3}]
Out[4]= {1, 2, 3}

In[5]:= AlgebraicIntegerQ[AlgebraicNumberDenominator[1/Sqrt[1 + I]] / Sqrt[1 + I]]
Out[5]= True
```

## AlgebraicNumberNorm

Gives the field norm of an algebraic number.

- `AlgebraicNumberNorm[a]` — the norm of the algebraic number `a`, defined as the
  product of the roots of its minimal polynomial (equivalently, the product of the
  conjugates of `a` over the rationals).
- `AlgebraicNumberNorm[a, Extension -> theta]` — the norm of `a` **relative to the
  field** `Q(theta)`, for `a` an element of `Q(theta)`.

`a` may be an integer, a rational, a radical, `GoldenRatio`, a `Root` object, or an
`AlgebraicNumber` object. For a primitive integer minimal polynomial
`c_n x^n + ... + c_0` the absolute norm is `(-1)^n c_0 / c_n`, computed directly
from the two coefficients — so an integer or rational returns itself, and the value
is exact. The relative norm uses transitivity of the norm in the tower
`Q ⊆ Q(a) ⊆ Q(theta)`: `N_{Q(theta)/Q}(a) = N_{Q(a)/Q}(a)^{[Q(theta):Q(a)]}`, i.e.
the absolute norm raised to the tower index — so a rational `r` has relative norm
`r^{[Q(theta):Q]}`. The norm is multiplicative over a fixed field.

Attributes `{Listable, Protected}` — `AlgebraicNumberNorm[{a1, ...}]` threads to one
norm per element, with any trailing `Extension` option repeated. Default option
`Extension -> None` (the absolute norm); `Automatic` also means the absolute norm,
and of repeated settings the first wins. A non-algebraic argument emits
`AlgebraicNumberNorm::nalg`; an argument that is not an element of the extension
field emits `ToNumberField::nnfel` ("Sqrt[2] does not belong to the algebraic number
field generated by Sqrt[3]."); no argument is `AlgebraicNumberNorm::argx`, a second
positional argument `AlgebraicNumberNorm::nonopt`, an option other than `Extension`
`AlgebraicNumberNorm::optx` (v0.476); each stays unevaluated. Requires FLINT; a
`USE_FLINT=0` build leaves the head unevaluated.

```
In[1]:= AlgebraicNumberNorm[Sqrt[2]]
Out[1]= -2

In[2]:= AlgebraicNumberNorm[GoldenRatio]
Out[2]= -1

In[3]:= AlgebraicNumberNorm[1/Sqrt[Sqrt[2] + 3]]
Out[3]= 1/7

In[4]:= AlgebraicNumberNorm[{2 Sqrt[2], E^(Pi I/8), 1 + I}]
Out[4]= {-8, 1, 2}

In[5]:= AlgebraicNumberNorm[Sqrt[2], Extension -> E^(Pi I/4)]
Out[5]= 4

In[6]:= AlgebraicNumberNorm[{2, Sqrt[5]}, Extension -> Sqrt[5]]
Out[6]= {4, -5}
```

Since the norm is multiplicative, a prime norm implies primality: `9 + Sqrt[10]`
has norm `71` (a prime), so it is irreducible in `Z[Sqrt[10]]`. Units of a number
field have norm `±1`.

**Wave 5 (2026-11).** An `Extension` value that is not an explicit algebraic number is the one `::nalg` names.

## AlgebraicNumberTrace

Gives the field trace of an algebraic number.

- `AlgebraicNumberTrace[a]` — the trace of the algebraic number `a`, defined as the
  sum of the roots of its minimal polynomial (equivalently, the sum of the
  conjugates of `a` over the rationals).
- `AlgebraicNumberTrace[a, Extension -> theta]` — the trace of `a` **relative to the
  field** `Q(theta)`, for `a` an element of `Q(theta)`.

`a` may be an integer, a rational, a radical, `GoldenRatio`, a `Root` object, or an
`AlgebraicNumber` object. For a primitive integer minimal polynomial
`c_n x^n + ... + c_0` the absolute trace is `-c_{n-1} / c_n`, computed directly from
the two coefficients — so an integer or rational returns itself, and the value is
exact. The relative trace uses transitivity of the trace in the tower
`Q ⊆ Q(a) ⊆ Q(theta)`: `Tr_{Q(theta)/Q}(a) = [Q(theta):Q(a)] · Tr_{Q(a)/Q}(a)`, i.e.
the absolute trace scaled by the tower index — so a rational `r` has relative trace
`r · [Q(theta):Q]`. The trace is additive over a fixed field. (It is the additive
counterpart of [`AlgebraicNumberNorm`](../builtins/algebra.md#algebraicnumbernorm),
which is the multiplicative one.)

Attributes `{Listable, Protected}` — `AlgebraicNumberTrace[{a1, ...}]` threads to one
trace per element, with any trailing `Extension` option repeated. Default option
`Extension -> None` (the absolute trace). A non-algebraic argument emits
`AlgebraicNumberTrace::nalg`; an argument that is not an element of the extension
field emits `AlgebraicNumberTrace::ext`; either stays unevaluated. Requires FLINT; a
`USE_FLINT=0` build leaves the head unevaluated.

```
In[1]:= AlgebraicNumberTrace[5 + Sqrt[2]]
Out[1]= 10

In[2]:= AlgebraicNumberTrace[GoldenRatio]
Out[2]= 1

In[3]:= AlgebraicNumberTrace[Root[#1^4 + 11 #1^3 + #1^2 + #1 + 1 &, 1]]
Out[3]= -11

In[4]:= AlgebraicNumberTrace[{5 + Sqrt[2], E^(Pi I/8)}]
Out[4]= {10, 0}

In[5]:= AlgebraicNumberTrace[5, Extension -> Sqrt[2]]
Out[5]= 10

In[6]:= AlgebraicNumberTrace[E^(2 Pi I/3), Extension -> ToNumberField[{2^(1/3), E^(2 Pi I/3)}, All][[1, 1]]]
Out[6]= -3
```

The trace is additive over a fixed field: `Tr(a + b) = Tr(a) + Tr(b)`. The absolute
trace is the sum of `a`'s conjugates, so `AlgebraicNumberTrace[a]` equals the sum of
the roots of `MinimalPolynomial[a, x]`.

**Wave 5 (2026-11).** An `Extension` value that is not an explicit algebraic number is the one `::nalg` names; of repeated `Extension` options the first is in force; `AlgebraicNumberTrace[]` is `::argx`.

## Internal`NumberFieldCanonical

The canonical form of a rational function whose coefficients are constant
algebraic numbers, over the number field `K` they generate (added 2026-11-27).
- `Internal`NumberFieldCanonical[e]`

**Features**:
- `Protected`. An internal head, for code that compares or accumulates
  coefficients (the GeneralisedGoursat package's `gK`, `Apart`'s coefficients).
- `e` is a rational expression in symbols whose constants are `I`, radicals of
  rationals, roots of unity and `Root` objects; `K = Q(atoms)` is built once
  (the `nfrat` engine of `Together`/`Cancel`). The answer is
  `numerator/denominator`, both expanded over the product basis of the input's
  own atoms, every constant reduced in `K`, the denominator the product of its
  monic irreducible-over-`K` pieces scaled to primitive integral coordinates.
  Two equal functions give identical output, whatever their spelling.
- Unlike `Together` and `Cancel`, which keep a numeric algebraic denominator as
  written (as the reference does), a constant denominator is inverted over `K`:
  `Internal`NumberFieldCanonical[(1 + Sqrt[3])/(2 + Sqrt[3])]` is
  `-1 + Sqrt[3]`, and `Internal`NumberFieldCanonical[((323649410643402 I)/49 -
  (1216699821399148 Sqrt[3])/49)/(-3972673504943 I - 1500800399100 Sqrt[3])]` is
  `186/49 - (236 I Sqrt[3])/49`. A constant input is accepted.
- `$Failed` when `e` has no algebraic atom, another head (`Log`, a symbolic
  radical `Sqrt[k]`), an inexact coefficient, or a field past the engine's
  bounds.

## Internal`ConstantField

The number field `K` of every constant algebraic number of an expression,
built exactly as a tower (added 2026-11-30, v0.6917; `src/simp/simp_constfield.c`).
- `Internal`ConstantField[e]` is `{n, gens}`: `n = [K : Q]` and `gens` the
  generators, simplest first.

**Features**:
- `Protected`. The atoms are radicals of constants nested to any depth, `I`,
  `Root` objects and `AlgebraicNumber`, wherever they occur in `e`, including
  inside function arguments. Each is placed by factoring its polynomial over the
  field built from the simpler atoms (Trager's norm method). The factor is chosen
  on rigorous ball enclosures of the principal value. A nested radical that lies
  in that field is not a generator:
  `Internal`ConstantField[{Sqrt[1 + Sqrt[2]], Sqrt[23 + 17 Sqrt[2]], Sqrt[82 + 58 Sqrt[2]]}]`
  is `{4, {Sqrt[2], Sqrt[1 + Sqrt[2]]}}`.
- A generator is written in its simplest certified form:
  `Internal`ConstantField[(3 + 2 Sqrt[2])^(1/4)]` is `{4, {Sqrt[2], Sqrt[1 + Sqrt[2]]}}`,
  and `Internal`ConstantField[Sqrt[-3]]` is `{4, {I, Sqrt[3]}}`.
- `$Failed` when `e` has no algebraic constant, a constant the field arithmetic
  does not read (`Sqrt[Pi]`), a branch no enclosure decides, or `n > 64`.

## Internal`ConstantFieldReduce

Every constant of an expression written over the tower basis of its constant
field (added 2026-11-30, v0.6917).
- `Internal`ConstantFieldReduce[e]`

**Features**:
- `Protected`. Each maximal constant subexpression holding an algebraic atom is
  replaced by its value in `K = Internal`ConstantField[e]`, written as a sum of
  rational multiples of products of the generators. This is an exact rewrite
  that keeps the principal branch: radicals are denested where the field
  allows, and denominators are rationalised. Simplify takes this rewrite only
  where it scores lower; this head always takes it.
- `Internal`ConstantFieldReduce[{Sqrt[96 + 48 Sqrt[2]], 2^(1/4), Sqrt[3], Sqrt[1 + Sqrt[2]]}]`
  is `{4 2^(1/4) Sqrt[3] Sqrt[1 + Sqrt[2]], 2^(1/4), Sqrt[3], Sqrt[1 + Sqrt[2]]}`.
- `$Failed` when `Internal`ConstantField[e]` is.

## Apart

**Audit wave 4.** A transcendental kernel of the variable (`Sin[x]`, `Log[x]`) is a coefficient of the decomposition: `Apart[Sin[x]/(x^2 - 1), x]` is `Sin[x]/(2 (-1 + x)) - Sin[x]/(2 (1 + x))`.


Gives the partial fraction decomposition of a rational expression.
- `Apart[expr]`
- `Apart[expr, var]`
- `Apart[expr, var, Extension -> alpha]`
- `Apart[expr, var, Modulus -> p]`

**Features**:
- `Protected`, `Listable`.
- **Cyclotomic denominators** (2026-12-14). A binomial denominator
  `c x^k (x^m ± 1)` is split into cyclotomic polynomials directly
  (`x^m - 1 = Prod_{d | m} Phi_d`), not by the general factoriser, and when the
  whole denominator is such a squarefree binomial each numerator is read off in
  closed form, `N (-s x P_i'/m) mod P_i` with `s = ±1`, without an extended
  gcd. Every other denominator reduces the cofactor modulo each factor before
  inverting it, so the gcd runs at the factor's degree. `Apart[1/(x^n - 1), x]`
  cost about `n^2` (1.1 s at `n = 2000`, 3.6 s at `n = 4000`, nearly all of it
  Zassenhaus recombination in the factoriser); it is now 0.03 s at `n = 10^5`
  (36 terms). The reference returns `1/(x^n - 1)` unevaluated from
  `n = 500` on. The answers are the same as before (the inverses are unique).
- **Coefficients reduced over the number field** (2026-11-27). Over algebraic
  coefficients (`I`, `Sqrt[3]`, ...) each coefficient of the decomposition is
  reduced in the field (`Internal`NumberFieldCanonical`): the symbolic
  `RowReduce` returned quotients of unreduced field elements, so a degree-6
  denominator over `Q(I, Sqrt[3])` gave 110 leaves of 100-digit numbers
  (`-(u/(-3 + u^3)) + ((49 - 196 I Sqrt[3]) u)/(-429 + 540 I Sqrt[3] + 343 u^3)`,
  42 leaves, now). A squarefree denominator with algebraic coefficients takes the
  residue-formula (Bezout) path, which was gated on symbolic radicals only: over
  `Q(k)(I Sqrt[3])` 1.1 s -> 3 ms. A nested radical (`Sqrt[-567 - 324 Sqrt[3]]`)
  keeps the previous paths and spelling.
- **As the reference, v0.6137:** a denominator already split over radicals
  keeps its factors (`Apart[1/((z - Sqrt[2]) (z + Sqrt[2])), z]` is a sum of
  two terms; the radicals are treated as parameters and put back); a compound
  variable is decomposed in (`Apart[g[x[3]]/(x[3]^2 - 1), x[3]]` is
  `g[x[3]]/(2 (-1 + x[3])) - g[x[3]]/(2 (1 + x[3]))`); an expression free of
  the variable is returned as it is (`Apart[(a + b)/(c d), y]`).
- **Native partial fractions over Q and Q(params)** (v0.6072,
  `src/poly/ratfun.c`). The input is converted once and reduced; the
  denominator is factored with `fmpz_mpoly_factor` (an irreducible factor over
  `Z[x, params]` of positive degree in `x` is irreducible over `Q(params)`);
  factors free of `x` join the coefficient. With no parameters the
  decomposition is a CRT split and a `p`-adic expansion in `fmpq_poly`; with
  parameters, the same in `gr_poly` over `fmpz_mpoly_q` — replacing the
  symbolic `RowReduce`, which grew exponentially with the parameter count:
  `Apart[1/((x+a)(x+b)(x+c)(x+d)(x+f)), x]` 2.0 s → 1.6 ms (six parameters:
  a 60 s timeout → 3 ms). The factors are
  normalised to a positive leading coefficient in `var`, and each coefficient is
  one fraction over the parameters with its denominator factored:
  `Apart[x^3/(x - a), x]` is `a^2 + a x + x^2 + a^3/(-a + x)`,
  `Apart[1/((x + a)(x + b)), x]` is `1/((-a + b) (a + x)) + 1/((a - b) (b + x))`.
  One variable over Q(i) or a number field factors the denominator with the
  Trager engine and decomposes in `gr_poly` over the field (10 Gaussian linear
  factors 27 ms → 1.7 ms). `Extension` keeps the classical path.
- **Radical denominators are rationalised** (unreleased, ap-apart-rationalise),
  as the reference does: `Apart[1/(1 + Sqrt[1 + x^2])]` is
  `-x^(-2) + Sqrt[1 + x^2]/x^2`. A kernel is `b^(p/q)` whose base is a sum,
  product or power that depends on the variable (on `x` in `Apart[e, x]`; on
  any non-numeric symbol in `Apart[e]`): `Sqrt[c + d x]`, `(1 + x)^(1/3)`,
  `Sqrt[E^x]`, `Sqrt[1 + Sin[x]]`, `Sqrt[x/(1 + x)]`, nested ones
  (`Sqrt[1 + Sqrt[1 + x]]`) and several at once. When one occurs in a
  denominator, the denominator is multiplied by the norm cofactor over the
  radical's field (the conjugate for a square root, `1 - r + r^2` for a cube
  root; in general the inverse modulo `den(b) g^L - num(b)`, from
  `PolynomialExtendedGCD`), the numerator is reduced modulo the same relation,
  and the rational function in `x` is decomposed with the radicals as
  parameters; a term is spread over the radical monomials of its numerator.
  Radicals over one base share a generator (`Sqrt[1 + x]` and `(1 + x)^(1/3)`
  are powers of `(1 + x)^(1/6)`). Left alone, as in the reference: a symbol
  base (`Sqrt[x]`, which the generator pass decomposes in `x^(1/2)`), a number
  (`Sqrt[2]`), a bare kernel (`Sqrt[Sin[x]]`, `Sqrt[Log[x]]`), `Sqrt[c x]`
  with a number `c > 0`, a radical in the numerator only, and a denominator
  whose norm vanishes (`x + Sqrt[x^2]`). Deviation: in `Apart[e, x]` a radical
  constant in `x` (`Sqrt[1 + a]`) stays a coefficient over `Q(Sqrt[1 + a])`,
  where the reference rationalises it too. The gate is one read-only scan; a
  rational function never passes it.
- **`Apart[expr]` picks the last variable** in canonical order, as the reference
  does. When the denominator is free of it, the answer is a polynomial in that
  variable with coefficients in Q(params), each kept as one factored fraction
  (v0.6115): `Apart[1/((x - 1) (x + 2)) + y]` is `1/((-1 + x) (2 + x)) + y`.
  It used to be spread over the expanded denominator, term by term. The
  variable may be a kernel (`y[3]`, `Sin[z]`, `Log[x]`); it is mapped to a
  fresh symbol for the decomposition, so
  `Apart[1/((Sin[z] - 1) (Sin[z] + 1))]` is
  `1/(2 (-1 + Sin[z])) - 1/(2 (1 + Sin[z]))`.
- **`Modulus -> p`** (v0.6072): partial fractions over the integers modulo a
  prime, one variable (`fmpz_mod_poly` factor, CRT, digits):
  `Apart[1/(x^3 - 1), x, Modulus -> 7]` is `6/(3 + x) + 3/(5 + x) + 5/(6 + x)`.
- Writes `expr` as a polynomial in `var` together with a sum of ratios of polynomials with minimal denominators.
- If `var` is not specified, intelligently selects the main polynomial variable natively.
- **Algebraic-generator substitution.** When the input is a rational function of a radical or fractional power `g = u^(1/m)` (e.g. `Sqrt[x]`, `y^(1/3)`), the decomposition happens in `g`: the generator is substituted for a fresh symbol, `Apart` runs in that symbol, then `g` is back-substituted — so `Apart[1/((Sqrt[x]+2)(Sqrt[x]+3))]` gives `1/(2+Sqrt[x]) - 1/(3+Sqrt[x])`. The explicit two-argument form applies this too, but only when the radical is a genuine radical of `var` itself (`Apart[f[Sqrt[x]], x]`); a radical of any other symbol is left as an opaque constant in `var`.
- Implements exact undetermined coefficients algebraically leveraging row-reduced identity expansions over algebraic inputs avoiding recursive fractional losses natively.
- **Fast path (plain rationals over Q).** When `var` is a symbol and every coefficient is rational (no other symbol / radical / fractional power), the decomposition runs natively in FLINT `fmpq_poly` (`flint_apart_over_q`): a distinct-factor CRT split (`xgcd`) followed by a `p_i`-adic expansion, replacing the `O(S^2+)` symbolic `RowReduce`. High-degree denominators drop from tens of seconds to sub-second (`Apart[(x-99)/((x+2)^60 (x-3)^40), x]`: ~15.6 s → ~0.74 s). The multivariate / algebraic case declines to the classical elimination path, so output is unchanged.
- When `Together[expr]` produces a numerator or denominator that is not polynomial in the chosen variable and no algebraic-generator substitution applies (e.g. fractional-power inputs whose Together'd form is `y^(1/3)/(y - 1)`), the matrix-of-coefficients algorithm cannot apply; Apart returns the `Together` form unchanged rather than synthesising a spurious zero.
- **Option `Extension -> alpha`** (Phase 0 of the Integrate plan) factors the denominator over `Q(alpha)` before partial-fraction decomposition runs, splitting reducible-over-extension factors (e.g. `x^2 - 2` into `(x - Sqrt[2])(x + Sqrt[2])` under `Extension -> Sqrt[2]`) and producing the corresponding linear-factor partial fractions. The pre-`Together` step is also extension-aware so any algebraic-number cancellations in numerator/denominator fire before splitting.

```mathematica
In[1]:= Apart[1/((1+x)(5+x))]
Out[1]= 1/(4 (1 + x)) - 1/(4 (5 + x))

In[2]:= Apart[(x^5-2)/((1+x+x^2)(2+x)(1-x))]
Out[2]= 2 - x + (-1 - x/3)/(1 + x + x^2) + 1/(9 (-1 + x)) - 34/(9 (2 + x))

In[3]:= Apart[(x+y)/((x+1)(y+1)(x-y)), x]
Out[3]= 2 y/((1 + y)^2 (x - y)) - (-1 + y)/((1 + x) (1 + y)^2)

In[4]:= Apart[1/(y^(2/3) - 1/y^(1/3))]
Out[4]= y^(1/3)/(-1 + y)

In[5]:= Apart[1/(x^2 - 2), x, Extension -> Sqrt[2]]
Out[5]= -1/2 1/(Sqrt[2] (Sqrt[2] + x)) + 1/4 Sqrt[2]/(-Sqrt[2] + x)

In[6]:= Apart[1/((Sqrt[x] + 2) (Sqrt[x] + 3)), x]
Out[6]= 1/(2 + Sqrt[x]) - 1/(3 + Sqrt[x])
```

## Subresultants

**Audit wave 4.** A compound variable (`y[1]`, `Sin[x]`) is accepted, as Resultant accepts it.


- `Subresultants[poly1, poly2, var]`: Gives the list of **principal
  subresultant coefficients** (PSCs) of `poly1` and `poly2` treated as
  polynomials in `var`.
- The list has length `Min[Exponent[poly1, var], Exponent[poly2, var]] + 1`.
- The first element equals `Resultant[poly1, poly2, var]`; the first `k`
  entries vanish exactly when the polynomials have `k` common roots
  (multiplicity counted), so the index of the first non-zero entry is the
  degree of `PolynomialGCD[poly1, poly2, var]`.
- Computed efficiently by a subresultant polynomial-remainder sequence (the
  same Bronstein γ/β/δ recurrence as `Resultant`), reading off the leading
  coefficient `s_p = lc(R_p)^{δ_p} / s_{p-1}^{δ_p - 1}` at each chain degree
  (the cumulative `s_{p-1}` factor is what makes degree gaps correct even when
  the preceding coefficient is not a unit); defective (degree-gap) indices come
  out as `0`. Inputs with algebraic-number coefficients (e.g. `Sqrt[2]`) fall
  back to the Sylvester-minor determinant definition. `var` must be a symbol;
  PSCs are polynomials in the coefficients of the inputs.

```
In[1]:= Subresultants[2x^7 + 3x^3 - 7x + 1, 3x^5 - 17x + 21, x]
Out[1]= {273612691817, 68946901, 1299537, 16641, 0, 9}

In[2]:= Subresultants[(x - 1)(x - 2)(x - 3), (x - 1)(x - 4)(x - 5), x]
Out[2]= {0, 12, -4, 1}

In[3]:= Subresultants[(x - 1)^5 (x - 2)(x - 3), (x - 1)^4 (x - 4)(x - 5), x]
Out[3]= {0, 0, 0, 0, 144, 18, 1}

In[4]:= Subresultants[a x^3 + b x^2 + c x + d, x^3 - 5 b x - 7 a, x]
Out[4]= {-343 a^6 + ... - d^3, -7 a^2 b + 25 a^2 b^2 - 5 b^3 + 10 a b c + c^2 - b d, -b, 1}

In[5]:= Length[Subresultants[x^50 + a, x^20 + b, x]]
Out[5]= 21
```

**Wave 5 (2026-11).** `Modulus -> m`: computed over Z/m (inputs reduced first).

## SubresultantPolynomials

- `SubresultantPolynomials[poly1, poly2, var]`: Gives the list of
  **subresultant polynomials** `{S_0, ..., S_m}` of `poly1` and `poly2` treated
  as polynomials in `var`, where `m = Exponent[poly2, var]`.
- Requires `Exponent[poly1, var] >= Exponent[poly2, var]` and **exact**
  coefficients; otherwise emits `SubresultantPolynomials::npolys` and stays
  unevaluated.
- The list has length `m + 1`. Its first element is
  `Resultant[poly1, poly2, var]`; its last element is `poly2` (up to a leading
  power of `lc[poly2]` when `Exponent[poly1, var] > Exponent[poly2, var] + 1`).
- The degree of `S_j` is at most `j`, and the coefficient of `var^j` in `S_j`
  is the `j`-th principal subresultant coefficient, i.e.
  `Subresultants[poly1, poly2, var][[j+1]]`. Defective (degree-gap) entries are
  lower-degree polynomials or `0`.
- Computed efficiently by the subresultant polynomial-remainder sequence (the
  same Bronstein γ/β/δ recurrence as `Subresultants`): each chain member `R_p`
  is the defective subresultant of index `deg(R_{p-1}) - 1`, and the regular
  subresultant of degree `deg(R_p)` is `R_p` rescaled by
  `(lc(R_p) / s_prev)^{δ_p - 1}`. Algebraic-number coefficients fall back to the
  determinant-polynomial definition.

```
In[1]:= SubresultantPolynomials[(x - 1)^2 (x - 2) (x - 3), (x - 1) (x - 4)^2, x]
Out[1]= {0, -36 + 36 x, 38 - 49 x + 11 x^2, -16 + 24 x - 9 x^2 + x^3}

In[2]:= SubresultantPolynomials[a x^3 + b x^2 + c x + d, 3 a x^2 + b x + c, x]
Out[2]= {4 a^2 c^3 + 2 a b^3 d - 18 a^2 b c d + 27 a^3 d^2,
         -2 a b c + 9 a^2 d - 2 a b^2 x + 6 a^2 c x, c + b x + 3 a x^2}

In[3]:= SubresultantPolynomials[2 x^7 + 3 x^3 + 5 x - 1, 7 x^6 + 8 x - 9, x]
Out[3]= {-183782157189, -761749829 + 3208696817 x,
         -3143546 + 11222638 x + 3838135 x^2,
         -21609 + 163611 x - 49392 x^2 + 64827 x^3, 0,
         -49 + 371 x - 112 x^2 + 147 x^3, -9 + 8 x + 7 x^6}

In[4]:= First[%] - Resultant[2 x^7 + 3 x^3 + 5 x - 1, 7 x^6 + 8 x - 9, x]
Out[4]= 0
```

**Wave 5 (2026-11).** `Modulus -> m`: computed over Z/m (inputs reduced first).

## IrreduciblePolynomialQ

**Audit wave 4.** `Modulus -> p` tests irreducibility over GF(p) (`IrreduciblePolynomialQ[x^2 + 1, Modulus -> 2]` is False).


- `IrreduciblePolynomialQ[poly]`: Returns `True` if `poly` is an irreducible
  polynomial over the rationals (treating any algebraic-number coefficient
  as an independent variable, per the reference's `Extension -> None` default).
- `IrreduciblePolynomialQ[poly, Extension -> alpha | {alpha_1, ...}]`: Tests
  irreducibility over the field extension `Q(alpha_1, alpha_2, ...)`.
- `IrreduciblePolynomialQ[poly, Extension -> Automatic]`: Extends `Q` by every
  algebraic-number coefficient appearing in `poly` (via `extension_autodetect`)
  and tests irreducibility over that compositum.
- `IrreduciblePolynomialQ[poly, Extension -> All]`: Tests absolute
  irreducibility over `C`. A multivariate polynomial with rational
  coefficients is decided exactly: irreducible over `Q`, then one factorisation
  over `Q(t)`, `t` a root of a squarefree specialisation `poly(a, y)` (the one
  absolutely irreducible factor through the smooth point `(a, t)` is defined
  over `Q(t)`). `x^2 - 2 y^2` and `x^2 + x y + y^2` are `False` (they were
  `True`: only `Q(i)` was tried).
- `IrreduciblePolynomialQ[poly, GaussianIntegers -> True]`: Tests irreducibility
  over `Q(i)`. If any coefficient of `poly` is a `Complex` literal, Gaussian
  mode is auto-enabled even without the option.

**Features**:
- `Listable`, `Protected`. The evaluator threads any `List` first argument
  element-wise; the builtin itself sees only scalar polynomial inputs.
- Always returns `True` or `False` on a structurally valid call. Constant
  numeric inputs (`0`, `1`, `5`, `2/3`), non-polynomial expressions (`Sin[x]`,
  `Pi`, `Sqrt[x]`), and the empty polynomial return `False`; constants are
  not irreducible polynomials.
- Algorithm: factor `poly` over the resolved field, then count non-constant
  factors with multiplicity. The polynomial is irreducible iff exactly one
  non-constant factor (mult `1`) appears in the factorisation. Numeric
  units (`Integer`, `Rational`, `Complex` leaves) and any sub-expression
  whose leaves are all free of the polynomial variables are treated as
  constants.
- Extension dispatch:
  - `Extension -> None` (default): `Factor[poly]` over `Q`. Atomic
    algebraic constants in `poly` (`Sqrt[int]`, `Power[int, p/q]`) are
    *frozen* to fresh placeholder symbols before factoring so Mathilda's
    multivariate Factor doesn't silently re-apply `Extension -> Automatic`
    -- matching the reference's "treat algebraic-number coefficients like
    independent variables" semantics.
  - `Extension -> alpha`: dispatches to the public `Factor[poly, Extension -> alpha]`.
  - `Extension -> {alpha_1, ...}`: list-of-generators tower, same routing.
  - `Extension -> Automatic`: `Factor[poly, Extension -> Automatic]` --
    Mathilda's own auto-detect.
  - `Extension -> All` (absolute irreducibility):
    * Univariate degree `1` -> `True`; degree `>= 2` -> `False` (splits
      over `C`).
    * Multivariate: decided exactly. `poly` must be irreducible over the
      field `K` of its coefficients (`Q`, or `Q(gens)` for algebraic
      coefficients such as `Sqrt[2]`, `I` or `Root` objects). Then the other
      variables are specialised to integers so that one variable keeps its
      degree and the specialisation `g` is squarefree; a root `t` of `g` gives
      a smooth point, the one absolutely irreducible component through it is
      defined over `K(t)`, and `poly` is absolutely irreducible iff it stays
      irreducible over `K(t)` (one `Factor` with the extension). A rational
      smooth or unibranch point decides at once. Examples:
      `x^2 - Sqrt[2] y^2` -> `False` (it is `(x - 2^(1/4) y)(x + 2^(1/4) y)`),
      `y^4 - 3 Sqrt[2] (x^3 + 1)^2` -> `False`, `x^2 + y^2 + Sqrt[2]` -> `True`.
      Only when no admissible specialisation is found within the trial budget
      does it fall back to factoring over `Q(i)`.
- Gaussian mode (`GaussianIntegers -> True`, or auto-on for `Complex`-bearing
  input) calls `qa_factor_with_extension` directly on a `Complex[a, b] ->
  a + b I` lifted form of `poly` so the qa-factoring path sees the imaginary
  unit as a free symbol rather than an opaque `Complex` literal. The lifted
  form is intentionally un-evaluated to avoid Mathilda's
  `Times[b, I] -> Complex[0, b]` canonicalisation undoing the lift.

Multivariate inputs paired with an algebraic extension (`Extension -> α`,
`Extension -> All`, or `GaussianIntegers -> True`) take a separate path:
because the underlying `Factor[poly, Extension -> α]` only applies the
extension to single-variable polynomials, a multivariate poly that reaches
the no-extension fallback would otherwise look irreducible. To close that
gap, `IrreduciblePolynomialQ` runs a Hilbert-irreducibility specialisation
probe: pick the variable of maximum degree as the surviving univariate
indeterminate, substitute every other variable with each `c` in
`{2, 3, 5}`, factor the resulting univariate over the extension, and
flip the verdict to `False` only when *every* valid specialisation
produces `>= 2` non-constant factors. Hilbert's theorem says an
irreducible multivariate `p` stays irreducible under almost every integer
specialisation, so unanimous "reducible" probes are strong evidence; the
probe never downgrades a `False` from the cheap factor path (e.g. `x*y`).

Known limitations:
- The specialisation probe is necessary but not sufficient: a reducible
  multivariate polynomial whose factors degenerate at every probed `c`
  can slip through and report `True`. This is rare in practice and only
  affects polynomials with a small set of "bad" specialisations.
- `Modulus -> p` is not yet supported and is silently ignored.

Diagnostics:
- `IrreduciblePolynomialQ[]` emits `IrreduciblePolynomialQ::argx` and stays
  unevaluated.
- A trailing non-`Rule` past position `1` (e.g. `IrreduciblePolynomialQ[1, 2, 3]`,
  or an unknown option name like `IrreduciblePolynomialQ[x, Foo -> Bar]`)
  emits `IrreduciblePolynomialQ::nonopt` and stays unevaluated.

```mathematica
In[1]:= IrreduciblePolynomialQ[{x^2 - 1, x^2 - 2}]
Out[1]= {False, True}

In[2]:= IrreduciblePolynomialQ[{x^2 + 1, x^3 - 8}]
Out[2]= {True, False}

In[3]:= IrreduciblePolynomialQ[{x^4 - 4 y^2, x^4 - 2 y^2}]
Out[3]= {False, True}

In[4]:= IrreduciblePolynomialQ[x^2 + 2 I x - 1]
Out[4]= False

In[5]:= IrreduciblePolynomialQ[x^2 + 1, GaussianIntegers -> True]
Out[5]= False

In[6]:= IrreduciblePolynomialQ[x^2 + 2 Sqrt[2] x + 2]
Out[6]= True

In[7]:= IrreduciblePolynomialQ[x^2 + 2 Sqrt[2] x + 2, Extension -> Automatic]
Out[7]= False

In[8]:= IrreduciblePolynomialQ[{x^3 - 2, x^3 - 3}, Extension -> 2^(1/3)]
Out[8]= {False, True}

In[9]:= IrreduciblePolynomialQ[x^2 + 2, Extension -> {I, Sqrt[2]}]
Out[9]= False

In[10]:= IrreduciblePolynomialQ[{x^3 - 3, x^2 + 2 x y - 7}, Extension -> All]
Out[10]= {False, True}

In[11]:= IrreduciblePolynomialQ[{x^2 - 2 y^4, x^4 - 3 y^2}, Extension -> Sqrt[3]]
Out[11]= {True, False}

In[12]:= IrreduciblePolynomialQ[x^2 + y^2, GaussianIntegers -> True]
Out[12]= False

In[11]:= IrreduciblePolynomialQ[x^7 + 12 x y - 11, Extension -> All]
Out[11]= True
```

## PolynomialSqrt
`PolynomialSqrt[p]` gives a polynomial `s` with `s^2 == p` when `p` is a
perfect square -- every non-constant irreducible factor has even multiplicity;
the numeric content is carried through `Sqrt` -- and `$Failed` otherwise.
`PolynomialSqrt[p, x]` treats `p` as a polynomial in `x`, so the other
variables are part of the content. Attributes: `Protected`.

```mathematica
In[1]:= PolynomialSqrt[x^2 + 2 x + 1]
Out[1]= 1 + x

In[2]:= PolynomialSqrt[x^2 + 1]
Out[2]= $Failed

In[3]:= PolynomialSqrt[4 x^2 y^2, x]
Out[3]= 2 x Sqrt[y^2]
```

## MinimalPolynomial

`Extension -> None` (`Options[MinimalPolynomial]`) is no extension, and `Extension :> a` is `Extension -> a`: `MinimalPolynomial[Sqrt[2] + Sqrt[3], x, Extension -> None]` is `1 - 10 x^2 + x^4` (it stayed unevaluated).


**Audit wave 6.** A `Root` whose polynomial has algebraic coefficients is walked coefficient by coefficient: `MinimalPolynomial[Root[#^2 - Sqrt[2] &, 2], x]` is `-2 + x^4` (it was `-Sqrt[2] + x^2`).

**Audit wave 4.** A Root object with a symbolic coefficient is not an explicit algebraic number: the call stays unevaluated.


- `MinimalPolynomial[s, x]`: Returns the lowest-degree polynomial in `x` with
  integer coefficients, positive leading coefficient, and content `1` (GCD of
  coefficients equal to `1`) having the algebraic number `s` as a root.
- `MinimalPolynomial[s]`: Returns the minimal polynomial as a pure function
  (e.g. `1 - 10 #1^2 + #1^4 &`).
- `MinimalPolynomial[s, x, Extension -> a]`: Returns the characteristic
  polynomial of `s` in `Q(a)` over `Q(a)` — equal to `m_s(x)^([Q(a):Q]/[Q(s):Q])`
  when `s` lies in `Q(a)`; otherwise the call is left unevaluated.

**Features**:
- `Listable`, `Protected`. A `List` first argument threads element-wise.
- `s` may be built from integers and rationals, radicals (`Sqrt`,
  `Power[_, p/q]`), the imaginary unit, roots of unity (`Power[E, I Pi r]`),
  `Root[f &, k]` objects, and the field operations `Plus`/`Times`/`Power`.
- Non-algebraic input (e.g. `Pi`, `Log[2]`) is left unevaluated.

**Algorithm**: each algebraic atom of `s` is replaced by a fresh auxiliary
variable carrying a polynomial defining relation (negative powers become
reciprocal variables `D w - 1`, so every relation stays polynomial). The
auxiliaries are eliminated from `x - s` by repeated `Resultant`, the result is
made primitive over `Z` and factored, and the unique irreducible factor that
vanishes at `s` (chosen by a high-precision numeric test) is returned. The
`Extension` form uses the tower law on the degrees produced by the same core,
with membership `s ∈ Q(a)` verified through the primitive-element degree
`[Q(a, s) : Q] = [Q(a) : Q]`.

```
In[1]:= MinimalPolynomial[Sqrt[2] + Sqrt[3], x]
Out[1]= 1 - 10 x^2 + x^4

In[2]:= MinimalPolynomial[(1 + I)/Sqrt[2], x]
Out[2]= 1 + x^4

In[3]:= MinimalPolynomial[Root[2 #1^3 - 2 #1 + 7 &, 1] + 17, x]
Out[3]= -9785 + 1732 x - 102 x^2 + 2 x^3

In[4]:= MinimalPolynomial[Sqrt[2], x, Extension -> E^(I Pi/4)]
Out[4]= 4 - 4 x^2 + x^4
```


**Trigonometric atoms (v0.6491).** Cos, Sin and Tan of a rational multiple of π
are algebraic. cos(pπ/q) is a root of T_q(t) − (−1)^p, and the irreducible factor
vanishing at the number is kept: `MinimalPolynomial[Cos[Pi/9], x] = -1 - 6 x + 8 x^3`.

**Wave 5 (2026-11).** Accepts `AlgebraicNumber[theta, coeffs]` and `Root[Function[{y}, body], k]`; a `Root` index outside `1..deg` and an inexact number stay unevaluated; `::ivar` names the offending variable.

## Audit wave 4 notes

- **SubresultantPolynomialRemainders.** A non-polynomial argument is `SubresultantPolynomialRemainders::npoly` and stays unevaluated.
