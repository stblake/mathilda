# DawsonF

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DawsonF[z]`**

gives the Dawson integral F(z) = Exp\[-z^2\] Integrate\[Exp\[t^2\], {t, 0, z}\] = Sqrt\[Pi\]/2 Exp\[-z^2\] Erfi\[z\].

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= DawsonF[1.]
Out[1]= 0.53808
```

The definition

```mathematica
In[2]:= Exp[-1.] NIntegrate[Exp[t^2], {t, 0, 1}]
Out[2]= 0.53808
```

```mathematica
In[3]:= N[DawsonF[1], 30]
Out[3]= 0.538079506912768419136387420408

In[4]:= {DawsonF[0], DawsonF[Infinity]}
Out[4]= {0, 0}

In[5]:= DawsonF[{0.5, 1., 2.}]
Out[5]= {0.424436, 0.53808, 0.30134}
```

About 1/(2 x) for large x, where Erfi alone overflows

```mathematica
In[6]:= DawsonF[100.]
Out[6]= 0.00500025
```

```mathematica
In[7]:= DawsonF[1. + I]
Out[7]= 0.990373 - 0.638873*I
```

On the imaginary axis it becomes an error function

```mathematica
In[8]:= DawsonF[I]
Out[8]= (1/2*I) E Sqrt[Pi] Erf[1]
```

```mathematica
In[9]:= D[DawsonF[x], x]
Out[9]= 1 - 2 x DawsonF[x]

In[10]:= Series[DawsonF[x], {x, 0, 7}]
Out[10]= x - 2/3 x^3 + 4/15 x^5 - 8/105 x^7 + O[x]^8
```

The only maximum for positive x

```mathematica
In[11]:= FindMaximum[DawsonF[x], {x, 1}]
Out[11]= {0.541044, {x -> 0.924139}}
```

It solves this equation

```mathematica
In[12]:= NDSolveValue[{y'[x] == 1 - 2 x y[x], y[0] == 0}, y[2], {x, 0, 2}] - DawsonF[2.] // Chop[#, 10^-5] &
Out[12]= 0
```

## Implementation notes

**Algorithm.** `builtin_dawsonf` answers `Infinity` with 0, then uses the evaluation scheme `sx_unary`.

A machine real goes to `sfx_dawson_r`, which has two ranges:

- For `|x| < 26` it multiplies `Sqrt[Pi]/2 Exp[-x^2]` by the machine `Erfi` kernel. The square `x^2` is split exactly into a double and its rounding error, and both parts enter the exponential, so the exponential does not lose digits for large `x`.
- For `|x| >= 26`, where `Erfi` would overflow, it sums the asymptotic series `1/(2x) Sum[(2k-1)!!/(2x^2)^k]`.

A machine complex number goes to `sfx_dawson_c`, the same product with the complex `Erfi` kernel. Any other number is given to the template `Sqrt[Pi]/2 Exp[-x^2] Erfi[x]`. For exact input the result is kept only when no `Erfi` is left in it. The derivative rule is `1 - 2 z DawsonF[z]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. The complex helper declines when `Erfi` overflows, and the template then decides. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Erfi](../../special-functions/Erfi/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- NIST DLMF, §7.2(ii) (definition of Dawson's integral).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_series_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series_dispatch.c)

## Notes & additional examples

### Notes

`DawsonF[z]` is Dawson's integral `F(z) = Exp[-z^2] Integrate[Exp[t^2], {t, 0, z}]`, equal to `Sqrt[Pi]/2 Exp[-z^2] Erfi[z]`. It is the function often written `D+(z)`. It is odd and entire.

- The product `Exp[-z^2] Erfi[z]` overflows for large real `z`; `DawsonF` does not.
- It gives the dispersion part of a Gaussian line shape (the imaginary part of the Faddeeva function on the real line is `2/Sqrt[Pi] DawsonF[x]`).
- Exact real arguments other than 0 stay symbolic. At `Infinity` and `-Infinity` the value is 0.
- See also: `Erfi`, `Erf`.
