# Hypergeometric2F1Regularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Hypergeometric2F1Regularized[a, b, c, z]`**

is the regularized Gauss hypergeometric function 2F1(a, b; c; z)/Gamma\[c\],

<details>
<summary>Notes</summary>

entire in a, b and c; continued to the whole plane with the cut z \> 1 taken from below.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= Hypergeometric2F1Regularized[1/2, 1/3, 5/2, 0.4]
Out[1]= 0.775113
```

The definition

```mathematica
In[2]:= Hypergeometric2F1[1/2, 1/3, 5/2, 0.4]/Gamma[2.5]
Out[2]= 0.775113
```

```mathematica
In[3]:= Hypergeometric2F1Regularized[a, b, c, 0]
Out[3]= 1/Gamma[c]

In[4]:= Hypergeometric2F1Regularized[1, 1, 2, z]
Out[4]= -Log[1 - z]/z
```

A polynomial

```mathematica
In[5]:= Hypergeometric2F1Regularized[-2, 3, 4, z]
Out[5]= 1/6 (1 - 3/2 z + 3/5 z^2)
```

Finite at a pole of Gamma[c]

```mathematica
In[6]:= Hypergeometric2F1Regularized[a, b, 0, z]
Out[6]= a b z Hypergeometric2F1Regularized[1 + a, 1 + b, 2, z]
```

```mathematica
In[7]:= Hypergeometric2F1Regularized[1., 2., -1., 0.3]
Out[7]= 2.24906
```

Gauss's sum at z = 1

```mathematica
In[8]:= Hypergeometric2F1Regularized[1/2, 1/3, 5/2, 1]
Out[8]= Gamma[5/3]/Gamma[13/6]
```

```mathematica
In[9]:= {Hypergeometric2F1Regularized[1/2, 1/2, 1, 0.3], 2 EllipticK[0.3]/Pi}
Out[9]= {1.0911, 1.0911}

In[10]:= N[Hypergeometric2F1Regularized[1/3, 1/4, 1/5, 1/2], 30]
Out[10]= 0.290010392429610079721091601253
```

Complex on the branch cut z > 1

```mathematica
In[11]:= Hypergeometric2F1Regularized[1/2, 1/2, 1, {0.1, 0.5, 2.}]
Out[11]= {1.02651, 1.18034, 0.834627 - 0.834627*I}
```

Symbolic calls stay

```mathematica
In[12]:= Hypergeometric2F1Regularized[a, b, c, z]
Out[12]= Hypergeometric2F1Regularized[a, b, c, z]
```

## Implementation notes

**Algorithm.** `builtin_hypergeometric_2f1_regularized` calls `hg_named_reg` with two upper parameters. The steps are:

1. Machine arguments go to the compiled kernel of `Hypergeometric2F1` in its regularized form, through `hg_machine_head`. Points it declines, and arbitrary precision, go to Arb's regularized function (`flint_num_hyp_certified`), which works at the poles of `Gamma[c]` too and raises the working precision until the digits are certain.
2. At an exact `c = -m`, a non-positive integer with `m <= 2000`, the series is shifted: the result is `Pochhammer[a, m + 1] Pochhammer[b, m + 1] z^(m + 1)` times the function with `a + m + 1`, `b + m + 1` and `m + 2`.
3. Otherwise `HypergeometricPFQ` is evaluated. If it has a closed form (a polynomial, a logarithm, Gauss's sum at 1), that is divided by `Gamma[c]`; if not, the call stays symbolic with its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision, ordinary expressions for the exact rules. Scalar calls also compile in `Compile[]`.

**Complexity / limits.** On the cut `z > 1` the value from below is taken. The function diverges at `z = 1` when `c <= a + b`, unless it is a polynomial. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Hypergeometric1F1Regularized](../../special-functions/Hypergeometric1F1Regularized/), [Hypergeometric0F1Regularized](../../special-functions/Hypergeometric0F1Regularized/), [HypergeometricPFQRegularized](../../special-functions/HypergeometricPFQRegularized/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §15.2 (Gauss's function and its regularized form; 15.2.3 is the limit at c = -m).
- Source: [`src/special_functions/hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hypergeopfq.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hypergeopfq.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`Hypergeometric2F1Regularized[a, b, c, z]` is `Hypergeometric2F1[a, b, c, z]/Gamma[c]`. Its series for `Abs[z] < 1` is `Sum[Pochhammer[a, k] Pochhammer[b, k] z^k/(Gamma[c + k] k!), {k, 0, Infinity}]`, continued to the plane cut along `z > 1`. It is entire in `a`, `b` and `c`.

- At `c = -m`, with `m = 0, 1, 2, ...`, the first `m + 1` terms vanish and the value is a multiple of `z^(m + 1)`.
- On the cut the value is the limit from below.
- At `z = 1` Gauss's sum `Gamma[c - a - b]/(Gamma[c - a] Gamma[c - b])` holds when `c > a + b`.
- The derivative is not evaluated.
- See also: `Hypergeometric2F1`, `HypergeometricPFQRegularized`, `LegendreP`, `EllipticK`.
