# Power

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x ^ y or Power\[x, y\] represents x to the power y. Power is Listable, NumericFunction, and OneIdentity. Integer exponents are reduced exactly (repeated squaring on GMP); Rational and Real exponents evaluate numerically when the base is numeric; Power\[0, 0\] stays Indeterminate; Sqrt\[x\] is canonicalised to Power\[x, 1/2\].

## Examples (15)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (8)

```mathematica
In[1]:= Sqrt[45]
Out[1]= 3 Sqrt[5]

In[2]:= (a * b)^2
Out[2]= a^2 b^2

In[3]:= (-1)^(3/2)
Out[3]= -I

In[4]:= (-1)^(7/4) In[4b]:= (-1)^(-1/5)        (* floor reduces exponent into [0,1) *) Out[4b]= -(-1)^(4/5)
Out[4]= $Failed

In[5]:= 18^(1/3)
Out[5]= 2^(1/3) 3^(2/3)

In[6]:= 12^(1/3)
Out[6]= 2^(2/3) 3^(1/3)
```

3 and 5 share eff 1/3 -> grouped

```mathematica
In[7]:= 60^(1/3)
Out[7]= 2^(2/3) 15^(1/3)
```

Uniform exps -> stays

```mathematica
In[8]:= 6^(1/3)
Out[8]= 6^(1/3)
```

### Applications (7)

```mathematica
In[9]:= 2^200
Out[9]= 1606938044258990275541962092341162602522202993782792835301376

In[10]:= (1/2)^-5
Out[10]= 32

In[11]:= 27^(2/3)
Out[11]= 9

In[12]:= 0^0
Out[12]= Indeterminate

In[13]:= (3 + 4 I)^10
Out[13]= -9653287 + 1476984*I

In[14]:= Sqrt[-12]
Out[14]= (2*I) Sqrt[3]

In[15]:= N[2^(1/2), 40]
Out[15]= 1.414213562373095048801688724209698078570
```

## Implementation notes

**Algorithm.** `builtin_power` evaluates `Power[base, exp]`. `Power[x]` is x; `Power[b, e1, e2, ...]` is right-associated into `Power[b, Power[e1, e2, ...]]` (right-associative grouping). The two-argument core handles, in order: infinity/`Indeterminate` algebra (`0^Infinity -> 0`, `1^Infinity -> Indeterminate` with message, `Infinity^n` by sign of n, etc.); numeric exact folding (integer/rational/bigint powers via GMP, e.g. exact `2^10`, `(1/2)^3`); inexact Real/MPFR exponentiation; partial radical simplification of `integer^(p/q)` (pulling out perfect-power factors so `Sqrt[8] -> 2 Sqrt[2]`); `(b^m)^n -> b^(m·n)` and product/zero/one identities; and `Sqrt`-style rational-exponent canonicalisation. `Sqrt[x]` is a thin wrapper (`builtin_sqrt`) that rewrites to `Power[x, 1/2]`. Symbolic cases that cannot be reduced return `NULL`, leaving the call unevaluated. `Power` is `ONEIDENTITY | LISTABLE | NUMERICFUNCTION | PROTECTED` (note: not Flat/Orderless — exponentiation is neither associative nor commutative).

**Data structures.** `Expr*` trees; exact integer/bigint exponentiation uses GMP `mpz`, rationals via `make_rational`, and MPFR for high-precision reals. Radical factor extraction works on integer factorisation of the base.

**Complexity / limits.** Integer powers are `O(log exp)` GMP multiplies; radical canonicalisation costs a factorisation of the integer base.

- `Listable`.
- Simplifies integer powers of integers.
- A power of an exact 0 with an exact numeric exponent is decided by the
  certified sign of the exponent's real part: `0^(2 + I)`, `0^(Pi - 3)` and
  `0^(Sqrt[2] - 1)` are `0`; `0^(-2 + I)` and `0^(3 - Pi)` are
  `ComplexInfinity` (`Power::infy`); a zero real part is `Indeterminate`
  (`Power::indet`). These stayed unevaluated until 2026-11-28. An undecided
  sign keeps the power.
- An infinite base (`Infinity`, `-Infinity`, `ComplexInfinity`) to a complex
  power `a + b I` is read the same way: `|r^(a + b I)| = r^a` while the phase
  `b Log[r]` winds, so it is `ComplexInfinity` for `a > 0`, `0` for `a < 0`
  and `Indeterminate` (`Infinity::indet`) for `a == 0`: `Infinity^I` is
  `Indeterminate` (it stayed unevaluated). `(-Infinity)^Infinity` is
  `ComplexInfinity` and `(-Infinity)^-Infinity` is `0`. `Infinity^Infinity`
  remains `ComplexInfinity`, the documented table.
- A finite numeric base to `Infinity` / `-Infinity` is decided by the
  certified sign of `|b| - 1` (`b^-Infinity` is `(1/b)^Infinity`): `0` inside
  the unit circle, `Infinity` for a positive real base outside it and
  `ComplexInfinity` for any other, `Indeterminate` with `Infinity::indet` on it
  (`2^Infinity` → `Infinity`, `E^-Infinity` → `0`, `(-2)^Infinity` →
  `ComplexInfinity`, `I^Infinity` → `Indeterminate`); these stayed unevaluated
  (Power#1).
- `E^(I q Pi)` with q an integer or half-integer evaluates to ±1 or ±I (`E^(I Pi) = -1`, `E^(-I Pi/2) = -I`), as `Exp[I q Pi]` already did and the reference does. Other rational q stay symbolic (`E^(I Pi/4)`) (v0.458).
- An exact integer power is exact at any size GMP can represent; past that
  (at most `INT_MAX` limbs, an `unsigned long` exponent) it is `General::ovfl`
  and `Overflow[]` (`3^(2^62)`, `(2^1000/3)^(10^9)`), where `mpz_pow_ui` used to
  abort the process (v0.6594). The reciprocal of a negative base is canonical:
  `(-3)^-41` is `Rational[-1, 3^41]`, not `Rational[1, -3^41]`.
- `1^x` is the exact `1` for an exact `x`. An inexact exponent makes the answer
  inexact, as for any other base: `1^2.`, `1^2.5` and `1^(2. + I)` are `1.`,
  matching the reference (before v0.6634 they were the exact `1`, so
  `Compile[{{i, _Integer}}, i^2.][1]` disagreed with the interpreter). An
  arbitrary-precision exponent keeps its precision.
- A BigInt exponent: `(-1)^(2^70)` is `1`, `(-1)^(2^70 + 1)` is `-1`, `1^e` is
  `1`, `0^e` is `0` for `e > 0`, and `|b| >= 2` to a positive BigInt exponent is
  `Overflow[]`.
- `(+-I)^e` for a BigInt `e` uses period 4: `I^(2^64 + 1)` is `I` (v0.6598).
- An arbitrary-precision complex base to an integer exponent is computed by
  binary powering (exact zero parts stay zero), not `exp(n log z)`.
- `(-2^63)^(p/q)` is `(-1)^(p/q) 2^(63 p/q)`: `Sqrt[-2^63]` is
  `2147483648 I Sqrt[2]` (it negated INT64_MIN and crashed).
- A negative machine base to a non-integer machine exponent is
  `|x|^y (cos(pi y) + I sin(pi y))` with `pi y` reduced exactly
  (`mth_sincospi`, shared by the scalar builtin and the packed / NDArray
  kernel): `Sqrt[-1.]` is `0. + 1. I`, not `6.1*10^-17 + 1. I`.
- Machine contagion: an MPFR operand meeting a machine real is lowered to
  machine precision first, as in `Plus`/`Times` -- `Precision[N[Pi, 30]^1.5]`
  is `MachinePrecision` (it was 30); an exact exponent keeps the MPFR
  precision (`N[Pi, 30]^2`).
- Arbitrary-precision (MPFR) real powers: an integer exponent is `mpfr_pow_si`,
  a half-integer one `k/2` a square root (`mpfr_sqrt` / `mpfr_rec_sqrt`,
  correctly rounded for `k = ±1`; for `|k| > 1` the root with `8 + bits(k)`
  guard bits raised to `k`), other exponents `exp(y log x)` with guard bits.
  `1/Sqrt[r2]` at 60 digits costs a reciprocal square root instead of a log
  and an exp (~10x). The MPFR binary operations read an operand already at the
  working precision in place instead of copying it (results unchanged).
- Machine-precision powers are ONE computation on every surface -- the scalar
  builtin, a plain or packed List, a visible `NDArray`, `Compile[]` (scalar and
  rank-1, constant folding included), auto-compiled `Table`/`Sum` bodies and the
  numeric loop path all call `src/mth_machine_pow.h`, so they agree bit for bit.
  A real `x^n` with an integer `n` (or an integer-valued Real exponent, `x^3.`):
  `n = 0, 1, 2, -1` are `1, x, x*x, 1/x`; `n = -2` and `3 <= |n| <= 32` are double-double
  binary powering (Dekker products, or the hardware FMA where `FP_FAST_FMA`,
  which yields the same bits) rounded once -- correctly rounded against MPFR on
  every random input tried, where libm `pow` is 0.51 ulp and plain binary
  powering 1.25 ulp at `n = 3`, 11 ulp at `n = 16` -- whenever `|x|^n` stays in
  `[2^-940, 2^940]`; anything else is libm `pow`. `x^0.5` for `x >= 0` is
  `sqrt`. A machine complex base under an integer exponent is binary powering
  in doubles (`I^2` is exactly `-1`) with a negative exponent inverted at the
  end by Smith's division; a real integer-valued exponent of a complex base in
  `Compile[]` takes the same route. Before the shared helper the interpreter used `pow` /
  `cpow`, `Compile[]` plain binary powering and the packed kernel `x*x*x`, so
  `x^3` differed in the last bit between them for ~26% of random reals
  (`x^5` ~51%, complex powers ~90%).
- Reduces radicals (e.g., `8^(1/2)` becomes `2*Sqrt[2]`).
- **A rational base with a rational exponent is put in the canonical radical
  form (v0.6697)** that `Times` uses (see Times). `n` and `d` are factored
  (int64 parts: trial division, then FactorInteger). Examples:
  `(2/3)^(5/3) = 2/3 (2/3)^(2/3)`, `(3/2)^(-1/2) = Sqrt[2/3]`,
  `(4/9)^(1/3) = (2/3)^(2/3)`, `(12/5)^(4/3) = 12/5 (3/5)^(1/3) 2^(2/3)`.
  The rule: each prime of `n` and `d` contributes `prime^t`, `t = +-e p/q`;
  `trunc(t)` goes to the rational coefficient and the fraction `f` (`|f| < 1`,
  the sign of `t`) stays a radical; radicals with the same `|f|` merge into
  `(P/N)^|f|`. So an integer part comes out even when neither `n` nor `d` is a
  perfect `q`-th power: `(4/9)^(2/3) = 2^(4/3) 3^(-4/3) = 2/3 (2/3)^(1/3)`,
  `(2/9)^(2/3) = 2^(2/3)/(3 3^(1/3))`, `(16/81)^(3/8) = 2/3 Sqrt[2/3]`. A
  positive integer under a negative exponent splits as the reciprocal of the
  positive one: `12^(-1/3) = 2^(-2/3) 3^(-1/3)` (the form `1/12^(1/3)`
  takes), `72^(-3/4) = 2^(-1/4)/(12 Sqrt[3])`; `6^(-1/3)` stays.
  A negative base under a negative exponent is `(-1)^(p/q) |n/d|^(p/q)` (on
  the principal branch `arg(-r) = arg(-1) = Pi`), each factor in its own
  canonical form: `(-4/9)^(-2/3) = -3/2 (-3/2)^(1/3)`,
  `(-16)^(-1/4) = -(-1)^(3/4)/2` (both stayed unevaluated before 2026-11-28).
  A negative base keeps its sign on the group that has its own exponent:
  `(-12)^(1/3) = (-3)^(1/3) 2^(2/3)`, `(-4)^(1/3) = (-1)^(1/3) 2^(2/3)`,
  `(-12)^(1/4) = (-3)^(1/4) Sqrt[2]`, `(-1/6)^(1/3)` stays, and
  `(-2/3)^(5/3) = -2/3 (-2/3)^(2/3)`. A square root is `I^p (n/d)^(p/2)`, so
  `(-2/3)^(3/2) = -2/3 I Sqrt[2/3]`.
  A Rational with a bigint part is split into its integer pieces when either
  piece simplifies (or the numerator is 1), each going through the integer-base
  path, which extracts the q-th-power factors of a bigint:
  `Sqrt[1/(5 10^39)] = 1/(50000000000000000000 Sqrt[2])`; with no factor to
  extract, `Sqrt[7/(3 10^25 + 1)]` stays as it is.
- A negative exact coefficient (other than `-1`) in a product under a rational
  power comes out as its magnitude, the sign staying inside:
  `Sqrt[-4 (1 - x^2)]` is `2 Sqrt[-1 + x^2]` and `(-8 a)^(1/3)` is
  `2 (-a)^(1/3)`, as in the reference (`(c w)^p = (-c)^p (-w)^p` for `c < 0`).
  Gated, like the positive case, on the magnitude reducing cleanly
  (v0.591). The reference also splits a coefficient that does not reduce
  (`Sqrt[12 a]` is `2 Sqrt[3] Sqrt[a]`); Mathilda keeps `Sqrt[12 a]`.
- Supports complex results for negative bases (e.g., `(-1)^(1/2)` becomes `I`).
  Higher-power cases for `q == 2` now also reduce: `(-1)^(3/2) → -I`,
  `(-1)^(5/2) → I`, `(-12)^(3/2) → -24 I Sqrt[3]` (the principal-branch
  rule `(-n)^(p/2) = I^p · |n|^(p/2)`).
- For a negative base, the residual `(-1)^(b/q)` exponent is reduced into
  `[0, 1)` by **floor** division of `p/q`, pulling out a `(-1)^a = ±1` sign
  that merges into the coefficient (the reference canonical form). This covers
  negative exponents and `|p| ≥ q` alike, e.g. `(-1)^(-1/5) → -(-1)^(4/5)`,
  `(-1)^(-2/3) → -(-1)^(1/3)`, `(-1)^(-7/5) → (-1)^(3/5)`, `(-1)^(5/4) →
  -(-1)^(1/4)`, `(-8)^(-1/3) → -(-1)^(2/3)/2`. Positive bases keep
  truncation toward zero (residual exponent in `(-1, 1)`), unchanged.
  Negative bases other than `-1` with even `q ≥ 4` (e.g. `(-16)^(1/4)`) are
  still left unevaluated.
- Distributes power over product if the exponent is an integer.
- **Nested rational powers compose for any base when `|inner exponent| < 1`.**
  `(B^r)^s → B^(r·s)` holds on the principal branch for *any* complex `B` when
  `r = p/q` is a non-integer rational with `|p| < q` (then `r·Arg(B)` stays in
  `(-π, π]`, so no branch cut is crossed). This works without a positivity
  assumption: `Sqrt[a^(2/3)] → a^(1/3)`, `Sqrt[Sqrt[a]] → a^(1/4)`. Inner
  exponents with `|p| ≥ q` (e.g. `a^(3/2)`) and symbolic inner exponents (e.g.
  `2^a`) still stay unevaluated.
- **An `Abs` base composes under exact rational exponents**:
  `(Abs[u]^p)^q → Abs[u]^(p q)` when `p` and `q` are both integers or
  `Rational`s, since `Abs[u]` is a nonnegative real. `Sqrt[Abs[x]^2]` is
  `Abs[x]`, `(Abs[x]^3)^(1/3)` is `Abs[x]`, `(Abs[x]^2)^(1/3)` is
  `Abs[x]^(2/3)`. This is what makes `Norm[{x}]` and `Norm[{{x}}, "Frobenius"]`
  `Abs[x]`. An irrational, inexact or symbolic exponent is left alone, as in the
  reference: `(Abs[x]^2)^Pi`, `(Abs[x]^2.)^0.5`, `(Abs[x]^2)^y`.
- **Positive numeric coefficient splits out of a mixed `Times` base** under a
  rational power: `(c·w)^(p/q) → c^(p/q) · w^(p/q)` when `c > 0` is a numeric
  rational/integer/real that fully reduces under `q` and `w` is the symbolic
  residual (valid for any `w` since `Arg(c) = 0`). Combined with the nested-power
  rule this gives `Sqrt[(1/27/a)^(2/3)] → 1/3 (1/a)^(1/3)`. Gated to fire only
  when the coefficient genuinely reduces, so `Sqrt[2 Pi]`, `(4 Pi)^(2/3)`,
  `Sqrt[2 Sqrt[3]]` stay nested.
- **Exact rational base, symbolic exponent** (v0.6146). The reference's normal forms, with `e` any non-numeric exponent (`Pi` and `Sqrt[2]` count) and `c = p/q`, `q > 1`:
  - `(1/n)^e` is `n^(-e)`: `(1/4)^(2 - 2 e)` is `4^(-2 + 2 e)`.
  - `(a/b)^(-r)` is `(b/a)^r` for `a < b`: `(2/3)^(-x)` is `(3/2)^x`, while `(4/3)^(-x)` stays.
  - `b^(c r)` takes an exact `q`-th root `R` of `b`: `4^(-D/2)` is `2^(-D)`, `8^(2 x/3)` is `2^(2 x)`, `(2^70)^(x/2)` is `34359738368^x`.
  - Otherwise, a base whose primes all share one power `K` is `R^(K c r)`: `64^(x/4)` is `2^(3 x/2)`, `1000^(x/2)` is `10^(3 x/2)`. Mixed powers split per prime, with `p^m` kept whole for an integer `m`: `12^(D/2)` is `2^D 3^(D/2)`, `72^(x/2)` is `2^(3 x/2) 3^x`. A root `R < 1` flips to `(1/R)^(-...)`.
  - A negative base splits off `(-1)^(c r)`, which is `I^(p r)` for `q = 2`: `(-1)^(x/2)` is `I^x`, `(-3)^(x/2)` is `I^x 3^(x/2)`. For `q > 2` only when the magnitude rewrites: `(-8)^(x/3)` is `(-1)^(x/3) 2^x`, `(-6)^(x/3)` stays.
  - A squarefree base (`6^(x/2)`, `(2/3)^(x/2)`), an integer coefficient (`4^(2 x)`) and a `Plus` exponent other than under `1/n` (`4^(1 + x/2)`) stay. A bignum base that is not an exact root is left alone where the reference factors it.
  - FeynCalc's Feynman-parameter prefactors meet in this form: `2^(D/2) 4^(-D/2)` is `2^(-D/2)`.
- For `Power[Integer, Rational]` with positive base and positive
  `p/q` exponent, splits the base's prime factorisation into a
  product of distinct-prime powers grouped by reduced effective
  exponent (the reference canonical form). Triggers only when the
  resulting form is strictly more informative -- uniform-exponent
  inputs like `6^(1/3)` and `30^(1/3)` keep the compact form.

**Attributes:** `Listable`, `NumericFunction`, `OneIdentity`, `Protected`.

## References

**See also:** [Pi](../../mathematical-constants/Pi/), [E](../../mathematical-constants/E/), [Root](../../solutions-of-equations/Root/), [Positive](../../expression-information/Positive/), [Listable](../../expression-information/Listable/), [Infinity](../../mathematical-constants/Infinity/), [I](../../mathematical-constants/I/), [Plus](../../arithmetic/Plus/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on binary exponentiation.
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), on simplification of radical powers.
- Source: [`src/power.c`](https://github.com/stblake/mathilda/blob/main/src/power.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_bigint.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bigint.c)

## Notes & additional examples

### Notes

Integer powers use binary exponentiation and promote to GMP bigints, so `2^200`
is exact. A rational base with a negative integer exponent inverts and raises,
giving `(1/2)^-5 = 32`. Rational exponents trigger perfect-power extraction:
`27^(2/3)` reduces to `9`, while non-extractable cases such as `8^(1/3)` of a
non-cube stay symbolic. The indeterminate form `0^0` evaluates to
`Indeterminate` rather than `1`. Complex bases (Gaussian integers, negative
radicands) are handled in closed form, and irrational powers of numeric bases
evaluate to the requested precision under `N[...]`.
