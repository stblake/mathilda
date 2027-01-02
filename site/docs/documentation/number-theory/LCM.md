# LCM

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LCM[n1, n2, ...]`**

gives the least common multiple of the ni. Integers: the smallest non-negative integer they all divide (0 if any ni is 0). Rationals: lcm(p1/q1, p2/q2, ...) = lcm(p1, p2, ...) / gcd(q1, q2, ...). Gaussian integers and rationals: the lcm in Z\[i\], first-quadrant normalised -- LCM\[3 + I, 2\] is 2 + 4 I. LCM\[\] draws LCM::argm and an inexact argument LCM::exact; symbolic arguments stay unevaluated. Flat, Listable, OneIdentity, Orderless.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Worked examples (4)

```mathematica
In[1]:= GCD[3 + I, 2]
Out[1]= 1 + I

In[2]:= GCD[1/2 + I/3, 2]
Out[2]= 1/6

In[3]:= LCM[3 + I, 2]
Out[3]= 2 + 4*I

In[4]:= GCD[-1 - I]
Out[4]= 1 + I
```

### Applications (6)

```mathematica
In[5]:= LCM[3, 4, 5]
Out[5]= 60

In[6]:= LCM[12, 18, 30]
Out[6]= 180

In[7]:= LCM[0, 5]
Out[7]= 0

In[8]:= LCM[1/2, 2/3, 3/4]
Out[8]= 6

In[9]:= LCM @@ Range[1, 20]
Out[9]= 232792560

In[10]:= LCM[123456789, 987654321]
Out[10]= 13548070123626141
```

## Implementation notes

**Algorithm.** `builtin_lcm` mirrors `builtin_gcd`. It folds pairwise with `lcm(a,b)=ab/gcd(a,b)`: an `int64` fast path, a GMP path (`mpz_lcm`) when any argument is a `EXPR_BIGINT`, and a rational fold using `lcm(a/b, c/d) = lcm(a,c)/gcd(b,d)` (numerator accumulated with `mpz_lcm`, denominator with `mpz_gcd`). A zero argument zeroes the running LCM (and short-circuits). `LCM[]` is `1`, `LCM[x]` is `|x|`; non-rational arguments return `NULL`.

**Data structures.** GMP `mpz_t` accumulators; `expr_bigint_normalize` demotes results that fit in `int64`, and `mpz_pair_to_rational_expr` reduces the rational result. Shares the rational num/den coercion helpers with GCD.

**Attributes:** `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`.

## References

**See also:** [GCD](../../number-theory/GCD/), [Flat](../../expression-information/Flat/), [Listable](../../expression-information/Listable/), [OneIdentity](../../expression-information/OneIdentity/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [NumericFunction](../../expression-information/NumericFunction/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on the Euclidean algorithm and least common multiples.
- von zur Gathen & Gerhard, "Modern Computer Algebra", on GCD/LCM relations.
- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_chinese_remainder.c`](https://github.com/stblake/mathilda/blob/main/tests/test_chinese_remainder.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)

## Notes & additional examples

### Notes

LCM uses the identity `lcm(a, b) = a*b / gcd(a, b)` and folds across all
arguments, so `LCM[3, 4, 5]` gives `60` and `LCM[12, 18, 30]` gives `180`. The
absorbing convention `LCM[0, n] = 0` holds, matching the fact that zero is the
only common multiple involving zero. Pairwise reduction keeps intermediate values
small, and results promote to GMP bigints when they exceed machine-word range.
