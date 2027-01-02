# Hypergeometric1F1Regularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Hypergeometric1F1Regularized[a, b, z]`**

is the regularized Kummer function 1F1(a; b; z)/Gamma\[b\], entire in a, b

<details>
<summary>Notes</summary>

and z.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= Hypergeometric1F1Regularized[1.5, 2.5, 0.7]
Out[1]= 1.16384
```

The definition

```mathematica
In[2]:= Hypergeometric1F1[1.5, 2.5, 0.7]/Gamma[2.5]
Out[2]= 1.16384
```

```mathematica
In[3]:= Hypergeometric1F1Regularized[a, b, 0]
Out[3]= 1/Gamma[b]

In[4]:= Hypergeometric1F1Regularized[1, 2, z]
Out[4]= (-1 + E^z)/z
```

Equal parameters leave an exponential

```mathematica
In[5]:= Hypergeometric1F1Regularized[a, a, z]
Out[5]= E^z/Gamma[a]
```

A polynomial, from the Laguerre family

```mathematica
In[6]:= Hypergeometric1F1Regularized[-2, 3, z]
Out[6]= 1/2 (1 - 2/3 z + 1/12 z^2)
```

Finite at a pole of Gamma[b]

```mathematica
In[7]:= Hypergeometric1F1Regularized[a, -1, z]
Out[7]= a (1 + a) z^2 Hypergeometric1F1Regularized[2 + a, 3, z]
```

And continuous there

```mathematica
In[8]:= {Hypergeometric1F1Regularized[1.5, -1., 0.7], Hypergeometric1F1Regularized[1.5, -1. + 1.*^-9, 0.7]}
Out[8]= {2.05716, 2.05716}
```

```mathematica
In[9]:= N[Hypergeometric1F1Regularized[1/3, 1/2, 2], 30]
Out[9]= 2.70927692604307029350049731342

In[10]:= Hypergeometric1F1Regularized[1.5, 2.5, {-1., 0., 1.}]
Out[10]= {0.427593, 0.752253, 1.41683}
```

The lower incomplete gamma function

```mathematica
In[11]:= 0.7^1.5 Hypergeometric1F1Regularized[1.5, 2.5, -0.7] - GammaRegularized[1.5, 0, 0.7] // Chop
Out[11]= 0
```

## Implementation notes

**Algorithm.** `builtin_hypergeometric_1f1_regularized` calls `hg_named_reg` with one upper parameter. The steps are:

1. Machine arguments go to the compiled kernel of `Hypergeometric1F1` in its regularized form, through `hg_machine_head`. Points it declines, and arbitrary precision, go to Arb's regularized function (`flint_num_hyp_certified`), which works at the poles of `Gamma[b]` too and raises the working precision until the digits are certain.
2. At an exact `b = -m`, a non-positive integer with `m <= 2000`, the series is shifted: the result is `Pochhammer[a, m + 1] z^(m + 1)` times the function with parameters `a + m + 1` and `m + 2`.
3. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form (a polynomial, an exponential, an error function), that is divided by `Gamma[b]`; if not, the call stays symbolic with its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision, ordinary expressions for the exact rules. Scalar calls also compile in `Compile[]`.

**Complexity / limits.** The function is entire, so every finite numeric call has a value. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Hypergeometric2F1Regularized](../../special-functions/Hypergeometric2F1Regularized/), [Hypergeometric0F1Regularized](../../special-functions/Hypergeometric0F1Regularized/), [HypergeometricPFQRegularized](../../special-functions/HypergeometricPFQRegularized/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §13.2 (Kummer's equation; the regularized solution is 13.2.3).
- Source: [`src/special_functions/hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hypergeopfq.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hypergeopfq.c)

## Notes & additional examples

### Notes

`Hypergeometric1F1Regularized[a, b, z]` is Kummer's function divided by a gamma function, `Hypergeometric1F1[a, b, z]/Gamma[b]`. Its series is `Sum[Pochhammer[a, k] z^k/(Gamma[b + k] k!), {k, 0, Infinity}]`. It is entire in `a`, `b` and `z`. It is often written as a bold or Olver **M**.

- At `b = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the value is a multiple of `z^(m + 1)`.
- Exact calls without a closed form stay symbolic.
- The derivative is not evaluated.
- See also: `Hypergeometric1F1`, `HypergeometricU`, `HypergeometricPFQRegularized`, `GammaRegularized`.
