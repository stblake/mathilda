# Times

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x \* y \* ... or Times\[x, y, ...\] represents a product of terms. Times is Flat, Orderless, OneIdentity, Listable, and NumericFunction: nested Times is auto-flattened, factors are sorted, like factors are merged into Power, and integer products use exact GMP arithmetic. Numeric zero collapses the product; a Plus factor is left distributed (use Expand to distribute).

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= 2 * x * 3 * y
Out[1]= 6 x y

In[2]:= I * I
Out[2]= -1

In[3]:= 14/Sqrt[10]
Out[3]= 7 Sqrt[2/5]
```

### Applications (3)

```mathematica
In[4]:= 2^64 * 3
Out[4]= 55340232221128654848

In[5]:= (1/3)*(3/7)*7
Out[5]= 1

In[6]:= x y x z
Out[6]= x^2 y z
```

## Options & behaviour

**v0.6035.** A symbolic factor does not rescue `0 * Infinity`: `0 c ComplexInfinity` is `Indeterminate`, with `Infinity::indet`, as `0 ComplexInfinity` is.

**Infinities as factors (audit Wave 3, S11).** `ComplexInfinity` absorbs every
other nonzero factor -- a complex number, a symbol, any finite expression: `x
ComplexInfinity`, `I ComplexInfinity`, `ComplexInfinity Log[5]` and `(2 + 3 I)/0`
are all `ComplexInfinity` (an explicit `0` factor still gives `Indeterminate`; an
`Interval`, `SeriesData` or `Overflow[]` factor keeps its own rule). A directed
infinity's direction is kept a unit number: `2 I Infinity` is `I Infinity`, `(3 + 4
I) Infinity` is `(3/5 + 4/5 I) Infinity`, and a real numeric-quantity coefficient
gives the signed infinity by its certified sign (`Pi Infinity` and
`Infinity/Log[10]` are `Infinity`, `-Sqrt[2] Infinity` is `-Infinity`).

**v0.6600: a machine quotient is rounded once.** `a/b` parses to
`Times[a, Power[b, -1]]`. Evaluating that argument by argument rounds the
reciprocal and then the product, so `-0.3/0.1` was `-3.0` (the correctly rounded
quotient is `-2.9999999999999996`) and `x/x` was not `1.` at `x = 1.*^-300`. Times
now evaluates the base of a `Power[b, -1]` argument first. When `b` is a machine
divisor (a Real, a machine Complex, a float64/complex64 buffer, or a List of
these) and a machine numerator stands to its left (a Real, an Integer, a machine
Complex, a buffer or a List), the pair is evaluated as `Divide[a, b]`: one IEEE
division per element. Several divisors are multiplied first, `a/b/c` is
`Divide[a, b c]`: the same two roundings as a left fold, but independent of the
divisors' order (Times is Orderless, so `a b^-1 c^-1` and `a c^-1 b^-1` must be one
number; `Correlation`'s `c/(s_i s_j)` stays exactly symmetric). A divisor with no such
numerator, or one written first (`(1/b) a`), is the reciprocal as before. Symbolic
quotients are untouched.

## Implementation notes

**Algorithm.** `Times` carries `FLAT | ORDERLESS | LISTABLE | NUMERICFUNCTION | ONEIDENTITY`, so the evaluator flattens nested `Times`, threads over `List` args, and sorts canonically before `builtin_times` runs. The builtin does numeric folding and exponent collection.

It accumulates the rational/numeric coefficient into a running `num_prod` (with inexact contagion when a Real/MPFR factor is present); a numeric factor that cannot fold (e.g. an integer carrying a pending radical) is stashed as its own group. Each remaining factor is split into a `(base, exponent)` pair (a `BasePower`; bare factors get exponent 1, `Power[b,e]` is unpacked), and factors with structurally equal base are merged by summing exponents (`Plus` over the two exponents). A radical-canonicalisation pass folds factors of a positive integer base `b ≥ 2` appearing in the accumulated rational coefficient into a `Power[b, q]` group with rational q. The result is rebuilt as the numeric coefficient times the surviving `Power` groups; `0` short-circuits and a zero result returns 0.

**Data structures.** The `BasePower` struct (`{base, exponent}` — shared with `trig_canon.h`) in a linear `groups[]` array; coefficient arithmetic on exact int/rational/bigint with `eval_and_free` for symbolic recombination. Like-base lookup is linear scan with `expr_eq`. An overflow guard returns an `Overflow[]` sentinel.

**Complexity / limits.** Roughly `O(n^2)` from the linear base-grouping over n factors (canonical sort tends to make equal bases adjacent).

- `Flat`, `Orderless`, `Listable`.
- Combines numeric constants and groups identical bases into `Power` expressions.
- **An exact 0 is the power `0^1`.** It first joins a factor of base 0:
  `0 0^(1 - a)` is `0^(2 - a)`, `0 0^p` is `0^(1 + p)`, `0/0^p` is `0^(1 - p)`,
  `0 0^p f[x]` is `0^(1 + p) f[x]`. (Until 2026-11-28 the 0 absorbed the power
  and gave `0`, which is wrong wherever `Re[p] < 0`, where `0^p` is
  `ComplexInfinity`.) Otherwise 0 absorbs every factor that is finite wherever
  it is defined (`0 x`, `0 x^p`, `0 f[0^p]`, `0 Sin[x]`), but not one that may
  be infinite: a numeric function (one with the `NumericFunction` attribute) of
  a power of 0 with an undecided exponent or of an infinity. `0 Sin[0^p]`,
  `0 (x + 0^p)`, `0 x^0^p` and `0 E^(x Infinity)` stay as they are; a
  non-numeric head is opaque (`0 f[0^p]` is `0`). `0 DirectedInfinity[z]` is
  `Indeterminate` with `Infinity::indet`, as `0 Infinity` is. An inexact `0.`
  absorbs every finite factor (`0. 0^p` is `0.`). The test runs only when the
  coefficient is an exact 0, so other products pay nothing for it.
- **Exact rational radicals have one canonical form (v0.6697; `src/radcanon.c`).**
  The exact numbers of a product and its powers `r^e` of rationals with
  non-integer rational exponents are rewritten together. They are written over
  the gcd-free (coprime) basis of every integer involved, which takes gcds only
  and never factors. Each basis element's total exponent `t` then splits as
  `trunc(t)` into the coefficient plus a radical with `0 < |f| < 1`. Radicals
  with equal `|f|` merge into `P^|f|`, `N^-|f|` or `(P/N)^|f|`:
  `-1/3 Sqrt[3/2] = -1/Sqrt[6]`, `2 Sqrt[3/2] = Sqrt[6]`,
  `Sqrt[6]/3 = Sqrt[2/3]`, `6^(1/3)/2 = 3^(1/3)/2^(2/3)`,
  `30 Sqrt[2/15] = 2 Sqrt[30]`, `Sqrt[6] Sqrt[10] = 2 Sqrt[15]`,
  `1000000007 Sqrt[3/1000000007] = Sqrt[3000000021]`, while `2 Sqrt[2]` and
  `3 Sqrt[3/2]` stay.
  - A complex coefficient takes part through its content:
    `(3 + 6 I)/Sqrt[3] = (1 + 2 I) Sqrt[3]`.
  - One negative power `(-n)^e` with `0 < e < 1` (or `(-1)^e`) gives its sign
    to the merged radical of exponent `e`: `(-6)^(1/3)/2 = (-3)^(1/3)/2^(2/3)`,
    `(-2)^(1/3) 3^(1/3) = (-6)^(1/3)`, `(-1)^(1/3) 2^(1/3) = (-2)^(1/3)`.
  - Several negative powers take part only when a magnitude shares a factor
    with another factor of the product. Every sign then splits off and the
    signs combine: `(-3)^(1/3) (-1)^(2/3) 3^(2/3) = -3`,
    `(-2)^(1/3) (-4)^(1/3) = 2 (-1)^(2/3)`. With nothing shared they stay:
    `(-2)^(1/3) (-3)^(1/3)`.

  This replaces three special-case passes that each covered one shape. It
  matches the reference's automatic form on 250 of 255 checked products. The
  exceptions are one artefact of the reference's pairwise search: it leaves
  `2^(-2/3) 3^(-1/3) 5^(2/3)` unmerged, while merging `2^(-2/3) 5^(2/3)` on
  its own, and does the same inside `Power` on rational bases. Here the
  equal-exponent powers merge: `(5/2)^(2/3)/3^(1/3)`. `MATHILDA_NO_O5=1`
  turns the pass off for A/B checks.
- **Numeric bases under one symbolic exponent merge** (v0.594), as in the
  reference: `2^a 3^a` is `6^a`, `3^-a 5^a` is `(5/3)^a`, `2^a 3^a 5^-a` is
  `(6/5)^a`, and `Sinh[1]^a Cosh[1]^-a` is `Tanh[1]^a`. Since v0.6016 any
  exponent that is not an integer, a rational or a machine real counts, so a
  numeric one merges too: `2^Sqrt[2] 3^-Sqrt[2]` is `(2/3)^Sqrt[2]`, `2^Pi 3^Pi`
  is `6^Pi`, `2^I 3^-I` is `(2/3)^I` (rational exponents are the radical
  fusion's: `Sqrt[2]/Sqrt[3]` is `Sqrt[2/3]`). The exponents must be
  equal or exactly opposite, and every base a numeric quantity. Symbolic bases
  never merge: `x^a y^a` and `2^a f[1]^a` stay. `(b1 b2)^e = b1^e b2^e` needs
  all but one base to be a positive real, so a group admits at most one other
  base: `(-2)^a 3^a` is `(-6)^a`, while `(-2)^a (-3)^a` stays.
  - The merged power keeps the exponent of its non-positive base, if there is
    one, because only a positive base may be inverted to flip a sign.
  - Otherwise a group whose exponents all agree keeps that exponent
    (`3^-a 5^-a` is `15^(-a)`), and a mixed group takes the sign without a
    negative leading coefficient (`a`, not `-a`). A sum takes the sign whose
    last term is negative (v0.6016): `2^(1 + a) 3^(-1 - a)` is
    `(3/2)^(-1 - a)`, `2^(a - 1) 3^(1 - a)` is `(3/2)^(1 - a)`, and
    `2^(1 + Sqrt[3]) 3^(-1 - Sqrt[3])` is `(3/2)^(-1 - Sqrt[3])`. A last term
    with a complex coefficient reads as negative when the printer writes it
    with a minus (`-I t`, `(-1 + I) t`); a product flips only for a negative
    imaginary coefficient (`2^(-I t) 3^(I t)` is `(3/2)^(I t)`, while
    `(2/3)^((-1 + I) t)` stays); a complex number keeps the sign with a
    positive imaginary part (`2^(-I) 3^I` is `(3/2)^I`). Exponents with an
    inexact number do not merge (`2^(2.5 t) 3^(-2.5 t)` stays).
- **A power of a product splits off its positive numeric factors** (v0.6005),
  as in the reference, when it is a factor of a larger product and its
  exponent is not a number:
  - `y (2 x)^b` is `2^b x^b y`, and `x^a (Pi x)^b` is `Pi^b x^(a + b)`.
  - `(x/2)^b` contributes `2^-b`; `(3/2 x)^b` keeps `(3/2)^b`.
  - A negative number contributes its absolute value: `(-2 x)^b` gives
    `2^b (-x)^b`. A pure-imaginary coefficient does the same: `(2 I x)^b`
    gives `2^b (I x)^b`.
  - The rest of the base stays as one power: `(2 x y)^b` gives `2^b (x y)^b`.
  - A base that is all numeric, such as `(2 Pi)^b`, splits only when another
    factor shares one of its bases. So `Pi^a (2 Pi)^b` is `2^b Pi^(a + b)`
    and `Pi^(D/2) (2 Pi)^-D` is `2^-D Pi^(-D/2)`, while `y (2 Pi)^b` and
    `(-2 Pi)^b y` stay.
  - A lone `(2 x)^b` is not a product and stays.
  - The split factors are spliced into one flat product, so like bases
    combine before the numeric-base merge above can rebuild `(2 Pi)^b`.
- **Numeric powers whose bases share a factor are written over one coprime
  basis** (v0.6008) when an exponent is symbolic, as in the reference.
  - Examples: `4^a 6^b` is `2^(2 a + b) 3^b`, `8 2^a 4^b` is
    `2^(3 + a + 2 b)`, `12 2^n` is `3 2^(2 + n)`, `4^a/2` is `2^(-1 + 2 a)`, and
    `(2/3)^a (9/4)^b` is `(2/3)^(a - 2 b)`.
  - Powers of one base add their exponents first (`2 2^a` is `2^(1 + a)`),
    then powers with equal exponents are multiplied, so `2^a 8^a` is `16^a`;
    the basis is taken of the values that remain (v0.6225), so `6^x 4^x 9` is
    `8^x 3^(2 + x)` (24 and 9 refine to {3, 8}) and `2^a 8^a 4^b` is
    `4^(2 a + b)`. The equal-exponent merge then recombines what ends up equal
    or opposite.
  - **Negative rational bases** (v0.6225, issue #126) join through their
    magnitude: `(-n)^e` is `(-1)^e n^e` for every complex `e`. The sign goes
    back onto a basis element of the power's own value whose exponent is
    still `e`, else into one `(-1)^(e1 + e2 + ...)`: `(-2)^x/2` is
    `(-1)^x 2^(-1 + x)`, `(-6)^x/3` is `(-2)^x 3^(-1 + x)`, `(-6)^x/4` is
    `(-3)^x 2^(-2 + x)`, `(-2)^x (-8)^y` is `(-1)^(x + y) 2^(x + 3 y)`, and
    `(-9)^(1 + x) (-12)^x 4` is `(-1)^(1 + 2 x) 3^(2 + 3 x) 4^(1 + x)`. So
    `(-2)^x/2 - (-1)^x 2^(x - 1)` is `0`.
    - Two negative powers under one exponent never multiply their
      magnitudes: `(-2)^x (-3)^x` stays, `(-2)^x (-4)^x` is
      `(-1)^(2 x) 2^(3 x)`. A negative power's magnitude meets a positive
      power of the same value only to cancel it: `(-1/2)^n 2^n` is `(-1)^n`,
      while `(-2)^x 2^x` is `(-4)^x`.
    - The number factors are multiplied first, and that coefficient merges
      with a negative power of the same base only when that power is the
      first (smallest base) to share a prime with it: `(-3)^x (-3)` is
      `(-3)^(1 + x)` and `(-4)^(2 + n) (-4) 2^(2 x)` is
      `(-1)^(3 + n) 2^(6 + 2 n + 2 x)`, while `(-1/2)^(2 x) (-8)^x (-1/2)` is
      `-(-1)^(3 x) 2^(-1 + x)` and `(-1/2)^x (-1/2) 4` (coefficient `-2`) is
      `-(-1)^x 2^(1 - x)`.
    - Not yet: a negative base under a rational exponent (`(-2)^(1/3)/2`,
      which the reference writes `(-1)^(1/3) 2^(-2/3)`), and Gaussian-integer
      coefficients (`(-2)^x/(2 I)`).
  - The basis comes from gcds alone. A product of huge prime powers such as
    `m^-7 (p/m^4)^(-1 - 3 e) (r/m^3)^(-1 + 4 e)` collapses with no integer
    factoring.
  - Bases that share nothing stay as they are (`3 4^a`, `2^a 3^b`).
  - A shared factor calls for the basis only when at least one of the two
    powers has a symbolic exponent (v0.6016): `17 Sqrt[17]` stays. Rewritten
    as `17^(3/2)` it evaluated straight back, an endless loop through `Times`
    (`$RecursionLimit::reclim`).
- Handles `I` as `Complex[0, 1]`.
- Returns `1` if no arguments are provided.
- **Machine overflow / underflow** (v0.6594), as for `Plus`: `10.^308 * 10`
  and `Exp[709.] Exp[709.]` are machine-precision MPFR values, and an
  underflowing product of nonzero operands (`1.*^-200 * 1.*^-200`, which was
  `0.`) is `1.*10^-400` at machine precision. `Overflow[]` only past the MPFR
  range or for an `Overflow[]` argument.
- A machine `0.` times a finite MPFR number is the machine `0.` (v0.6595):
  `Exp[1000.] 0.` was an MPFR zero, `0.e-15`.
- **Sign distribution.** A product of exactly two factors, a coefficient `-1`
  or `-1/n` and a sum, distributes the sign over the sum, as in the reference:
  `-(-1 + x)` is `1 - x`, `-(x + y) z` is `(-x - y) z` (the parser reads it as
  `Times[Times[-1, x + y], z]`), and `Times[-1/2, x + y]` is `(-x - y)/2`. Any
  other shape stays as it is: `Times[-1, x + y, z]`, `Times[-3/2, x + y]`,
  `Times[-1., x + y]` and `-(x + y)^2`.
- **Sqrt-coefficient absorption**: a non-trivial rational/integer coefficient
  combined with a single `Power[r, -1/2]` group folds into the canonical
  reference form `sign(c) * Sqrt[c^2 / r]`, then Power's existing
  rational-base extraction pulls out any newly-exposed perfect square:
  `14/Sqrt[10] → 7 Sqrt[2/5]`, `78/Sqrt[66] → 13 Sqrt[6/11]`,
  `(3/5)/Sqrt[2/5] → 3/Sqrt[10]`. Skipped when no square is actually
  extracted (e.g. `2/Sqrt[30]` stays as-is to preserve like-term
  collection in `Plus`).

**Attributes:** `Flat`, `Listable`, `NumericFunction`, `OneIdentity`, `Orderless`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [Orderless](../../expression-information/Orderless/), [Listable](../../expression-information/Listable/), [Power](../../arithmetic/Power/), [NumericFunction](../../expression-information/NumericFunction/), [I](../../mathematical-constants/I/), [Plus](../../arithmetic/Plus/), [Interval](../../arithmetic/Interval/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on arbitrary-precision integer multiplication.
- Geddes, Czapor & Labahn, "Algorithms for Computer Algebra" (1992), on canonical forms for products.
- Source: [`src/times.c`](https://github.com/stblake/mathilda/blob/main/src/times.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_arc_exact.c`](https://github.com/stblake/mathilda/blob/main/tests/test_arc_exact.c)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)

## Notes & additional examples

### Notes

Times shares the `Flat`, `Orderless`, and `OneIdentity` attributes with Plus, so
factors are flattened and canonically ordered. Repeated symbolic factors are
gathered into powers, turning `x y x z` into `x^2 y z`. Rational factors are
multiplied and reduced to lowest terms, and a product of reciprocals can cancel
exactly to `1`. Integer products promote to GMP bigints automatically when they
exceed machine-word range.
