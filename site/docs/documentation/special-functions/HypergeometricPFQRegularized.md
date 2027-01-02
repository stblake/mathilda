# HypergeometricPFQRegularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HypergeometricPFQRegularized[{a1, ...}, {b1, ...}, z]`**

is the regularized generalized hypergeometric function

<details>
<summary>Notes</summary>

pFq(a; b; z)/(Gamma\[b1\] ... Gamma\[bq\]), entire in the b's: at b\_j a non-positive integer it is the limit, the series restarted past the pole.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= HypergeometricPFQRegularized[{}, {}, z]
Out[1]= E^z
```

The product of 1/Gamma[3] and 1/Gamma[4]

```mathematica
In[2]:= HypergeometricPFQRegularized[{1, 2}, {3, 4}, 0]
Out[2]= 1/12
```

```mathematica
In[3]:= HypergeometricPFQRegularized[{1/2, 1/3}, {3/4, 5/4}, 0.5]
Out[3]= 0.991722
```

The definition

```mathematica
In[4]:= HypergeometricPFQ[{1/2, 1/3}, {3/4, 5/4}, 0.5]/(Gamma[0.75] Gamma[1.25])
Out[4]= 0.991722
```

Finite at a pole of the gamma function

```mathematica
In[5]:= HypergeometricPFQRegularized[{a, b}, {-1, c}, z]
Out[5]= a (1 + a) b (1 + b) z^2 HypergeometricPFQRegularized[{2 + a, 2 + b}, {3, 2 + c}, z]
```

```mathematica
In[6]:= HypergeometricPFQRegularized[{1.}, {-1., 2.}, 0.5]
Out[6]= 0.0471428
```

A polynomial

```mathematica
In[7]:= HypergeometricPFQRegularized[{-2, a}, {b, c}, z]
Out[7]= (1 - (2 a z)/(b c) + (a (1 + a) z^2)/(b (1 + b) c (1 + c)))/(Gamma[b] Gamma[c])
```

The dilogarithm

```mathematica
In[8]:= 0.5 HypergeometricPFQRegularized[{1, 1, 1}, {2, 2}, 0.5] - PolyLog[2, 0.5] // Chop
Out[8]= 0
```

```mathematica
In[9]:= N[HypergeometricPFQRegularized[{1/3}, {1/2, 1/4}, 2], 30]
Out[9]= 1.76514777141319899806333201355
```

A list as the last argument

```mathematica
In[10]:= HypergeometricPFQRegularized[{1/2}, {1, 2}, {0., 1., 2.}]
Out[10]= {1.0, 1.28352, 1.64398}
```

Symbolic calls stay

```mathematica
In[11]:= HypergeometricPFQRegularized[{a}, {b, c}, z]
Out[11]= HypergeometricPFQRegularized[{a}, {b, c}, z]
```

## Implementation notes

**Algorithm.** `builtin_hypergeometric_pfq_regularized` requires two lists and then tries, in order:

1. An `NDArray` or list as third argument is handled element by element, with the array kernel where it applies.
2. Machine numbers go to the compiled kernel (`hg_machine_pfq`). Points it declines, and arbitrary precision, go to `try_numeric` and from there to Arb's regularized function (`flint_num_hyp_certified`).
3. For an exact `bj = -m` with `m <= 2000` the series is shifted: every parameter grows by `m + 1`, `bj` becomes `m + 2`, and the result is multiplied by `z^(m + 1)` and the Pochhammer symbols of the upper parameters.
4. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form, that is divided by the gamma functions; if not, the call stays symbolic.

**Data structures.** Parameter lists are `List` expressions; numbers are (re, im) pairs of doubles or Arb balls. The three named regularized heads with one lower parameter end in this function and get their own name back.

**Complexity / limits.** The cost is that of the underlying series. There is no derivative rule. Attributes: `NumericFunction`, `Protected`. It is not `Listable`, because its parameters are lists.

**Attributes:** `NumericFunction`, `Protected`.

## References

**See also:** [Hypergeometric2F1Regularized](../../special-functions/Hypergeometric2F1Regularized/), [Hypergeometric1F1Regularized](../../special-functions/Hypergeometric1F1Regularized/), [Hypergeometric0F1Regularized](../../special-functions/Hypergeometric0F1Regularized/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §16.2 (generalized hypergeometric series; the regularized function in §16.2(v)).
- Source: [`src/special_functions/hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hypergeopfq.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)
- Tests: [`tests/test_hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hypergeopfq.c)

## Notes & additional examples

### Notes

`HypergeometricPFQRegularized[{a1, ..., ap}, {b1, ..., bq}, z]` is `HypergeometricPFQ` divided by `Gamma[b1] ... Gamma[bq]`. It is entire in every lower parameter.

- When some `bj = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the value is a multiple of `z^(m + 1)`.
- It converges for all `z` when `p <= q`, and for `Abs[z] < 1` when `p = q + 1`, with a continuation beyond.
- The first two arguments must be lists. A list as the third argument is threaded over.
- The derivative is not evaluated.
- See also: `HypergeometricPFQ`, `Hypergeometric0F1Regularized`, `Hypergeometric1F1Regularized`, `Hypergeometric2F1Regularized`.
