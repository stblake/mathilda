# RootApproximant

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RootApproximant[x]`**

gives an algebraic number -- a rational, a quadratic radical or a Root object -- whose value matches the approximate number x to its precision, choosing the candidate whose agreement with x most exceeds the size of its minimal polynomial (lower degree on a tie); when no candidate beats coincidence, the simplest rational that reproduces x to its full precision. RootApproximant\[x, n\] restricts the degree to at most n. Higher input precision recovers higher-degree numbers. Exact rationals are returned unchanged; other exact numeric input is approximated at machine precision. Works for real and complex x; Listable. Option: Method -\> {"DegreeCost" -\> c} adds c bits of cost per degree, favouring lower-degree answers.

## Examples (6)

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

**See also:** [RootReduce](../../algebra/RootReduce/), [D](../../calculus/D/), [Rational](../../arithmetic/Rational/), [Pi](../../mathematical-constants/Pi/)

- Source: [`src/poly/rootapproximant.c`](https://github.com/stblake/mathilda/blob/main/src/poly/rootapproximant.c)
- Specification: [`docs/spec/builtins/algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebra.md)
- Tests: [`tests/test_print.c`](https://github.com/stblake/mathilda/blob/main/tests/test_print.c)
- Tests: [`tests/test_rootapproximant.c`](https://github.com/stblake/mathilda/blob/main/tests/test_rootapproximant.c)
