# Hypergeometric0F1Regularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Hypergeometric0F1Regularized[b, z]`**

is the regularized confluent hypergeometric function 0F1(; b; z)/Gamma\[b\],

<details>
<summary>Notes</summary>

entire in b and z.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= Hypergeometric0F1Regularized[2, 1.5]
Out[1]= 1.96279
```

The definition

```mathematica
In[2]:= Hypergeometric0F1[2, 1.5]/Gamma[2]
Out[2]= 1.96279
```

```mathematica
In[3]:= Hypergeometric0F1Regularized[1/2, z]
Out[3]= Cosh[2 Sqrt[z]]/Sqrt[Pi]
```

Finite where the unregularized function has a pole

```mathematica
In[4]:= Hypergeometric0F1Regularized[-1, z]
Out[4]= z^2 Hypergeometric0F1Regularized[3, z]
```

```mathematica
In[5]:= Hypergeometric0F1Regularized[b, 0]
Out[5]= 1/Gamma[b]

In[6]:= {Hypergeometric0F1Regularized[1, 1.], BesselI[0, 2.]}
Out[6]= {2.27959, 2.27959}
```

A Bessel function without a gamma factor

```mathematica
In[7]:= {(1.5/2)^0.3 Hypergeometric0F1Regularized[1.3, -1.5^2/4], BesselJ[0.3, 1.5]}
Out[7]= {0.630958, 0.630958}
```

```mathematica
In[8]:= N[Hypergeometric0F1Regularized[1/3, 2], 30]
Out[8]= 4.85174932059874218262065468141

In[9]:= Hypergeometric0F1Regularized[2.5, 1. + I]
Out[9]= 1.04619 + 0.393223*I

In[10]:= Hypergeometric0F1Regularized[-2., {0.5, 1., 2.}]
Out[10]= {0.0235714, 0.21274, 2.14926}
```

Symbolic calls stay

```mathematica
In[11]:= Hypergeometric0F1Regularized[b, z]
Out[11]= Hypergeometric0F1Regularized[b, z]
```

## Implementation notes

**Algorithm.** `builtin_hypergeometric_0f1_regularized` calls `hg_named_reg` with no upper parameter. The steps are:

1. Machine arguments go to the compiled kernel through `hg_machine_head`. Points it declines, and arbitrary precision, go to Arb's regularized function (`flint_num_hyp_certified`), which works at the poles of `Gamma[b]` too.
2. `hg_0f1_halfint_exact` writes the values at `b = 1/2` and `b = 3/2` for an exact rational `z`.
3. At an exact `b = -m`, a non-positive integer with `m <= 2000`, the series is shifted: the result is `z^(m + 1)` times the function at `b = m + 2`.
4. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form, that is divided by `Gamma[b]`; if not, the call stays symbolic with its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision, ordinary expressions for the exact rules. Scalar calls also compile in `Compile[]`.

**Complexity / limits.** The function is entire, so every finite numeric call has a value. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Hypergeometric2F1Regularized](../../special-functions/Hypergeometric2F1Regularized/), [Hypergeometric1F1Regularized](../../special-functions/Hypergeometric1F1Regularized/), [HypergeometricPFQRegularized](../../special-functions/HypergeometricPFQRegularized/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §16.2 (generalized hypergeometric series; the regularized function in §16.2(v)).
- Source: [`src/special_functions/hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hypergeopfq.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hypergeopfq.c)
- Tests: [`tests/test_series_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series_dispatch.c)

## Notes & additional examples

### Notes

`Hypergeometric0F1Regularized[b, z]` is `Hypergeometric0F1[b, z]/Gamma[b]`, the series `Sum[z^k/(Gamma[b + k] k!), {k, 0, Infinity}]`. Dividing by the gamma function removes the poles, so it is entire in both `b` and `z`.

- With it, `BesselJ[n, x] = (x/2)^n Hypergeometric0F1Regularized[n + 1, -x^2/4]` for every `n`, including negative integers.
- At `b = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the result is `z^(m + 1)` times the function at `m + 2`.
- The derivative is not evaluated.
- See also: `Hypergeometric0F1`, `HypergeometricPFQRegularized`, `BesselJ`, `BesselI`.
