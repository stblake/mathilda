# FactorialPower

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FactorialPower[n, k]`**

The falling factorial n (n - 1) (n - 2) ... (n - k + 1). For non-negative integer k, expands to a product of k linear factors; equivalent to n! / (n - k)! when both are non-negative integers. For a negative integer k and numeric n, 1/((n + 1) ... (n + |k|)). For a non-integer numeric k (under N), Gamma\[n+1\]/Gamma\[n-k+1\].

**`FactorialPower[x, n, h]`**

The falling factorial with step h, x (x - h) ... (x - (n - 1) h); h^n Gamma\[x/h + 1\]/Gamma\[x/h - n + 1\] for a non-integer n. Evaluated for numeric x and h; symbolic arguments stay unevaluated.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= FactorialPower[5, 3]
Out[1]= 60

In[2]:= FactorialPower[n, 3]
Out[2]= (-2 + n) (-1 + n) n

In[3]:= FactorialPower[n, 0]
Out[3]= 1

In[4]:= D[x^n, {x, k}]
Out[4]= x^(-k + n) FactorialPower[n, k]
```

### Applications (3)

```mathematica
In[5]:= FactorialPower[10, 3]
Out[5]= 720

In[6]:= FactorialPower[x, 4]
Out[6]= (-3 + x) (-2 + x) (-1 + x) x

In[7]:= FactorialPower[10, 4] == 10!/6!
Out[7]= True
```

## Options & behaviour

- **v0.477**: the step form `FactorialPower[x, n, h]` = x (x - h) … (x - (n - 1) h)
  for a positive integer `n`, 1/((x + h) … (x + |n| h)) for a negative one, and
  h^n Gamma[x/h + 1]/Gamma[x/h - n + 1] otherwise, evaluated when `x` and `h` are
  numeric (`FactorialPower[5, 3, 2] = 15`, `FactorialPower[5, 1/2, 2] = 15
  Sqrt[Pi/2]/8`, `FactorialPower[-2.5, 1.5, 0.5] = ComplexInfinity`); a symbolic
  `x` or `h` stays. A negative integer `k` with numeric `n` now evaluates too
  (`FactorialPower[5, -2] = 1/42`).

A numeric `n` with an integer `k > 32` evaluates as the product (an exact rational for
`FactorialPower[1/2, 33]`, a machine real for `FactorialPower[2.5, 33]`).

**Machine surfaces.** A machine-real `FactorialPower[x, n]` or
`FactorialPower[x, n, h]` goes to one helper, `factorialpower_machine`, shared by
the scalar call, the binary (two-argument) and n-ary (three-argument) kernels and
`Compile[]`: the left-to-right product for an integer `n`, its reciprocal for a
negative one, `h^n Pochhammer[x/h - n + 1, n]` otherwise. `n = 0` keeps the exact
`1` (the kernels decline it to the List path).

## Implementation notes

`builtin_factorialpower` computes the falling factorial `n^(k) = n(n-1)...(n-k+1)`. It requires `k` to be a concrete non-negative integer (`k == 0` gives `1`; negative or symbolic `k` returns `NULL`). For integer/bignum `n` it accumulates the exact product in GMP (`mpz_mul` of `n-i`), normalising via `expr_bigint_normalize`. For symbolic `n` with small `k` (`<= 32`) it expands the literal product `Times[n, n-1, ..., n-k+1]` through `eval_and_free` so `Expand`/`D` can act on it. The 1-argument step-form is not handled here.

- `Protected`, `Listable`, `NumericFunction`.
- For non-negative integer $n$ and non-negative integer $k$: exact GMP product.
- For symbolic $n$ with concrete $k \le 32$: expands to an explicit product
  `Times[n, n - 1, ..., n - k + 1]` so `Expand` and `D` can act on it.
- Equivalent to $n! / (n - k)!$ when both arguments are non-negative integers.
- For a **non-integer numeric** $k$ (under `N`), evaluates the generalised form
  $\Gamma(n+1)/\Gamma(n-k+1)$ (real, complex, arbitrary precision); exact
  non-integer $k$ stays symbolic.
- Used as the symbolic-order derivative of a power: $D[x^n, \{x, k\}] = \mathrm{FactorialPower}[n, k]\, x^{n-k}$.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Expand](../../algebra/Expand/), [D](../../calculus/D/), [N](../../arithmetic/N/)

- Source: [`src/numbertheory/numbertheory.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/numbertheory.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

## Notes & additional examples

### Notes

`FactorialPower[n, k]` is the falling factorial `n (n-1) (n-2) ... (n-k+1)`, the product of `k` descending linear factors. For symbolic `n` it expands to that product, e.g. `FactorialPower[x, 4] = x (x-1) (x-2) (x-3)`, the basis polynomial that makes the forward difference operator behave like differentiation (Δ x^(k) = k x^(k-1)). For non-negative integers it equals the ratio of factorials `n! / (n-k)!`, as the identity check confirms.
