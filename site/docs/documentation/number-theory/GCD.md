# GCD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GCD[n1, n2, ...]`**

gives the greatest common divisor of the ni. Integers: the largest integer dividing them all (GCD\[\] is 0, GCD\[n\] is |n|). Rationals: gcd(p1/q1, p2/q2, ...) = gcd(p1, p2, ...) / lcm(q1, q2, ...). Gaussian integers and rationals (any non-real exact complex argument): the gcd in Z\[i\], normalised to its first-quadrant associate -- GCD\[3 + I, 2\] is 1 + I. An inexact argument draws GCD::exact; symbolic arguments stay unevaluated. GCD\[a, b\] LCM\[a, b\] == a b up to a unit. Flat, Listable, OneIdentity, Orderless.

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
In[5]:= GCD[12, 18, 30]
Out[5]= 6

In[6]:= GCD[2^20, 2^15]
Out[6]= 32768

In[7]:= GCD[1/2, 1/3]
Out[7]= 1/6

In[8]:= GCD[0, 5]
Out[8]= 5

In[9]:= GCD[2^60 - 1, 2^36 - 1]
Out[9]= 4095

In[10]:= GCD[Fibonacci[30], Fibonacci[18]]
Out[10]= 8
```

## Implementation notes

**Algorithm.** `builtin_gcd` folds the arguments pairwise. It classifies them in one pass and chooses a path: an `int64` fast path using the binary/Euclidean `gcd`/`lcm` helpers; a GMP path (`mpz_gcd`) when any argument is a `EXPR_BIGINT`; and a rational fold for rational-like inputs using the identity `gcd(a/b, c/d) = gcd(a,c)/lcm(b,d)`, accumulating numerator with `mpz_gcd` and denominator with `mpz_lcm`. `GCD[]` is `0`, `GCD[x]` is `|x|`. All numerators/denominators are taken in absolute value before folding; any non-rational argument makes the call return `NULL` (left symbolic).

**Data structures.** Pure GMP `mpz_t` running accumulators; results pass through `expr_bigint_normalize` to demote back to `EXPR_INTEGER` when they fit, and `mpz_pair_to_rational_expr` reduces a num/den pair (dividing by their `mpz_gcd`) into an `Integer` or canonical `Rational`. GMP's `mpz_gcd` uses a subquadratic (HGCD) algorithm.

**Attributes:** `Flat`, `Listable`, `OneIdentity`, `Orderless`, `Protected`.

## References

**See also:** [LCM](../../number-theory/LCM/), [Flat](../../expression-information/Flat/), [Listable](../../expression-information/Listable/), [OneIdentity](../../expression-information/OneIdentity/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/), [NumericFunction](../../expression-information/NumericFunction/)

- Knuth, "The Art of Computer Programming, Vol. 2: Seminumerical Algorithms", on the Euclidean algorithm.
- von zur Gathen & Gerhard, "Modern Computer Algebra", on GCD computation over the integers and rationals.
- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_audit_number_theory.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_number_theory.c)
- Tests: [`tests/test_bronstein_completeness.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_completeness.c)
- Tests: [`tests/test_bronstein_phase3.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_phase3.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)

## Notes & additional examples

### Notes

GCD folds the Euclidean algorithm across all arguments, so three-or-more-argument
calls such as `GCD[12, 18, 30]` reduce pairwise to `6`. It extends to rationals
via `gcd(a/b, c/d) = gcd(a,c)/lcm(b,d)`, giving `GCD[1/2, 1/3] = 1/6`. The
convention `GCD[0, n] = n` holds, since zero is divisible by every integer. Large
powers of two are handled exactly through GMP, with `GCD[2^20, 2^15] = 2^15 =
32768`. Two number-theoretic identities show through the arithmetic:
`gcd(2^m - 1, 2^n - 1) = 2^gcd(m,n) - 1`, so `GCD[2^60 - 1, 2^36 - 1] = 2^12 - 1 =
4095`; and Fibonacci numbers satisfy `gcd(F_m, F_n) = F_gcd(m,n)`, giving
`GCD[Fibonacci[30], Fibonacci[18]] = Fibonacci[6] = 8`.
