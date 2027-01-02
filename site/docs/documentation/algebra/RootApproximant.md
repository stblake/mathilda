# RootApproximant

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RootApproximant[x]`**

gives an algebraic number -- a rational, a quadratic radical or a Root object -- whose value matches the approximate number x to its precision, choosing the candidate whose agreement with x most exceeds the size of its minimal polynomial (lower degree on a tie); when no candidate beats coincidence, the simplest rational that reproduces x to its full precision. RootApproximant\[x, n\] restricts the degree to at most n. Higher input precision recovers higher-degree numbers. Exact rationals are returned unchanged; other exact numeric input is approximated at machine precision. Works for real and complex x; Listable. Option: Method -\> {"DegreeCost" -\> c} adds c bits of cost per degree, favouring lower-degree answers.

## Examples (18)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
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
```

Nothing significant: the plain rational

```mathematica
In[6]:= RootApproximant[7.1947934857234]
Out[6]= 137942876/19172597
```

### Applications (12)

```mathematica
In[7]:= RootApproximant[1.4142135623730951]
Out[7]= Sqrt[2]
```

A root of a cubic polynomial

```mathematica
In[8]:= RootApproximant[N[2^(1/3), 30]]
Out[8]= Root[-2 + #1^3 &, 1]
```

```mathematica
In[9]:= RootApproximant[N[Cos[2 Pi/7], 40]]
Out[9]= Root[-1 - 4 #1 + 4 #1^2 + 8 #1^3 &, 3]

In[10]:= RootApproximant[0.3333333333333333]
Out[10]= 1/3
```

Complex numbers too

```mathematica
In[11]:= RootApproximant[0.5 + 0.8660254037844386 I]
Out[11]= 1/2 (1 + I Sqrt[3])
```

```mathematica
In[12]:= RootApproximant[N[Sqrt[2] + Sqrt[3], 30]]
Out[12]= Root[1 - 10 #1^2 + #1^4 &, 4]
```

Guess a closed form from a numerical value

```mathematica
In[13]:= RootApproximant[NIntegrate[1/(1 + x^3), {x, 0, Infinity}]/Pi]
Out[13]= 2/(3 Sqrt[3])
```

Degree at most 2: only a long fraction fits

```mathematica
In[14]:= RootApproximant[N[2^(1/3), 30], 2]
Out[14]= 2801379783594428/2223456607720121
```

Too few digits of Sqrt[2], so the number is taken as the fraction it is

```mathematica
In[15]:= RootApproximant[1.41421356]
Out[15]= 35355339/25000000
```

A transcendental number gives a long fraction, a sign that nothing was found

```mathematica
In[16]:= RootApproximant[N[Pi, 30]]
Out[16]= 4422001152019829/1407566683404023
```

A high price on the degree

```mathematica
In[17]:= RootApproximant[N[2^(1/3), 30], Method -> {"DegreeCost" -> 50}]
Out[17]= 2801379783594428/2223456607720121
```

Threads over lists

```mathematica
In[18]:= RootApproximant[{0.25, 1.618033988749895}]
Out[18]= {1/4, 1/2 (1 + Sqrt[5])}
```

## Algorithm

Mathilda — RootApproximant: recognise an approximate number as an algebraic number.

```text
  RootApproximant[x]      the "simplest" algebraic number close to x
  RootApproximant[x, n]   the same, restricted to degree at most n
  Method -> {"DegreeCost" -> c}   add c bits of cost per unit of degree
```

### Algorithm

Let p be the precision of x in bits (53 for a machine number, the nominal precision of an MPFR number) and tol = 2^-(p - 4 - p/8) the relative tolerance a candidate must meet to be considered at all.

```text
  1. Normalise.  w = x, or w = 1/x when |x| < 1 (the reversed polynomial has
     the same coefficients, so recognising 1/x costs nothing extra and keeps
     every power of w at least 1).  When |w| >= 32 it is scaled by an exact
     power of two into [1, 2).  Relative error is preserved by both maps.
  2. Degree 1 (real x only): every continued-fraction convergent of x that
     lies in the tolerance ball (the convergents are the best rational
     approximations, so the most significant rational is among them).
  3. Degree D = 2, 3, ..., then a geometric schedule up to the limit:
     FLINT's L^2 lattice reduction (fmpz_lll) on the rows
         e_i | round(2^s Re w^i) | round(2^s Im w^i),   i = 0..D,
     with s = W - 2 - D log2|w| (so the rounding noise of the scaled powers
     stays below one unit).  The first reduced row is a polynomial P with
     P(w) ~ 0.  P is factored, and an irreducible factor whose root lies in
     the tolerance ball around w is certified (existence and uniqueness, by
     FLINT's Krawczyk test) and becomes an exact qqbar; the normalisation of
     step 1 is undone exactly (qqbar_mul_2exp_si, qqbar_inv).
  4. Every candidate is scored for significance (below), and the most
     significant acceptable one is returned, the lower degree on a tie.  When
     none is acceptable the answer is the plain rational: the simplest
     rational (Gaussian rational for complex x) within |x| 2^-p of x, which
     reproduces x to its full precision.
```

A degree-D search also finds every algebraic number of lower degree (the factor step isolates it), which is what makes the geometric degree schedule (1..8, 10, 12, 16, 20, 24, 32, 40, 48, 64, ...) sound: the work across degrees is bounded by a constant times the final LLL instead of growing

```text
quadratically with the degree limit.  The scan stops early once no candidate
```

of the next degree could outscore the accepted one (its score is bounded by dims p - 2 - dc D - T(D), which falls with D).

SELECTION: SIGNIFICANCE, NOT DEGREE ORDER

For a candidate a of degree D with minimal polynomial sum c_i t^i:

```text
    agreement    A = -log2(|a - x| / |x|), capped at p (bits beyond the
                     input's precision are not information);
    description  B = sum_i log2(1 + |c_i|);
    score          = dims A - B - dc D - T(D),
```

with dims = 1 for real x and 2 for complex x (a complex coincidence has to match two real coordinates, so its chance falls as eps^2), dc the DegreeCost

```text
option (default 0), and T(D) the threshold below.  A candidate is acceptable
```

when score >= 0.

```text
Why the excess dims A - B is the right statistic.  There are about 2^B
```

integer polynomials of description B, so by pigeonhole (Dirichlet) some of them have a root within 2^-B of any x: a coincidental candidate has

```text
A ~ B, and a candidate with A >> B is a relation the data supports.  For
```

rationals this is exact: a convergent h/k has |x - h/k| ~ 1/(k^2 a_{k+1}), so its excess is log2 of the next partial quotient, whose distribution

```text
(Gauss-Kuzmin, P(a >= 2^e) ~ 1.44 2^-e) is the null.  For a lattice vector
```

the excess is the log-deficit of its D + 1 coefficients below the vector norm -- each coefficient of a short vector falls short of the norm by a roughly constant number of bits -- so the chance level grows linearly in D and its spread like sqrt(D + 1).

The threshold is that chance level, plus its spread, plus a margin:

```text
    T(1) = 1.5 + log2(#convergents in the ball) + 2 sqrt(2) + 4
    T(D) = slope D + 2 sqrt(D + 1) + 4,   slope 3 (real), 3.5 (complex).
```

1.5 bits is the mean of log2 a_k (log2 of Khinchin's constant 2.69), and the

```text
log2 term pays for looking at several convergents.  The slopes are measured:
```

over 400 random machine reals the median excess of the reduced vector is 5.9, 8.5, 11.5, 13.6, 15.9, 17.7, 19.6 bits at D = 2..8 (~2.5 D + 1), over 300 random complex numbers ~2.9 D; the slope is set half a bit above that

```text
because the tail widens with D.  With these constants about 3.5% of random
```

machine reals, 1.3% at 30 digits, 2.5% at 100 digits and 2% of random complex numbers are (spuriously) given a non-rational answer, while every quadratic with coefficients of up to 4 digits and every cubic with 2-digit coefficients is recognised at machine precision (3-digit cubics about two

```text
times in three).  A 5- or 6-digit quadratic, or a 4-digit cubic, has a
```

description of 47-60 bits: at 53 bits it is indistinguishable from the coincidences every machine number has (a random double has quadratics of height 2^17.7 within an ulp), so it is not recognised there; at 30 digits it is.

The answer is the canonical form flint_qqbar_get_expr gives (the same form RootReduce produces): a rational, a quadratic radical expression, or Root[Function[minpoly], k] with the kernel's root order.

### Input Classes

```text
  - Integer, Rational and exact Gaussian rationals: returned unchanged.
  - Other exact numeric input (Pi, Sqrt[2], Root[...], AlgebraicNumber[...]):
    a machine-precision approximation is recognised, as the reference does.
  - Machine and arbitrary-precision reals and complex numbers: recognised.
  - Non-numeric input: unevaluated.  Listable, so lists (packed or not)
    thread.  A degree bound that is not a positive integer raises
    RootApproximant::intpm.
```

The result is exact and symbolic, so RootApproximant has no machine kernel, no packed fast path and no Compile[] lowering (deliberate; see the audit

```text
EXEMPT lists).  Ownership follows the builtin contract.
```

## Implementation notes

**Algorithm.** `builtin_rootapproximant` reads the options and the degree limit and calls `ra_recognise`. The number is first mapped to size between 1 and 32, by taking the reciprocal or dividing by a power of 2.

1. For a real number every convergent of the continued fraction within the tolerance is a candidate of degree 1.
2. For the degrees 2, 3, ... and then a sparser sequence, a lattice is built from the scaled powers `1, w, w^2, ...` and reduced with FLINT's `fmpz_lll`. The first reduced row gives a polynomial that is nearly zero at `w`. It is factored, and an irreducible factor with a certified root close enough to `w` is a candidate.
3. Each candidate gets a score: the number of bits in which it agrees with the input, minus the number of bits needed to write down its polynomial, minus a threshold that grows with the degree and measures what chance would give. The `"DegreeCost"` is subtracted here as well.

The candidate with the highest nonnegative score wins; on a tie the lower degree does. Without one, the answer is the simplest rational that reproduces the input to its full precision.

**Data structures.** Integer matrices and polynomials, complex balls and exact algebraic numbers (`qqbar`) from FLINT. `flint_qqbar_get_expr` converts the winner to a rational, a radical or a `Root` object.

**Complexity / limits.** The lattice reductions dominate and grow quickly with degree and precision. The search stops early when no higher degree can beat the best score. Without FLINT only exact rationals are handled. Attributes: `Listable`, `Protected`.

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

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [RootReduce](../../algebra/RootReduce/), [D](../../calculus/D/), [Listable](../../expression-information/Listable/), [Protected](../../expression-information/Protected/), [Integer](../../expression-information/Integer/), [Rational](../../arithmetic/Rational/), [Pi](../../mathematical-constants/Pi/)

- A. K. Lenstra, H. W. Lenstra and L. Lovász, *Factoring polynomials with rational coefficients*, Math. Ann. **261** (1982) 515-534.
- Source: [`src/poly/rootapproximant.c`](https://github.com/stblake/mathilda/blob/main/src/poly/rootapproximant.c)
- Specification: [`docs/spec/builtins/algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebra.md)
- Tests: [`tests/test_print.c`](https://github.com/stblake/mathilda/blob/main/tests/test_print.c)
- Tests: [`tests/test_rootapproximant.c`](https://github.com/stblake/mathilda/blob/main/tests/test_rootapproximant.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | `Automatic`, or `{"DegreeCost" -> c}` |

`{"DegreeCost" -> c}` subtracts `c` bits from the score of a candidate for each unit of its degree. `Automatic` is the same as `c = 0`. A larger `c` favours rationals and quadratic numbers.

### Notes

- The result is a guess. It agrees with the input to its precision, and its polynomial is short compared with the number of digits that agree, but that is not a proof. Repeat the computation with more digits: a true relation stays the same, a coincidence changes.
- More digits allow larger polynomials to be found. At machine precision expect quadratics with coefficients of up to about four digits.
- Exact rational numbers are returned unchanged. Other exact numbers are first evaluated at machine precision.
- Without a degree limit the degree searched is at most the precision in bits divided by 6, and at most 64.
- See also `Rationalize`, `RootReduce`, `MinimalPolynomial`, `FindIntegerNullVector`.
