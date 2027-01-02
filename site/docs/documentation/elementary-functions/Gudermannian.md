# Gudermannian

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Gudermannian[z]`**

gives the Gudermannian function 2 ArcTan\[Tanh\[z/2\]\] (ArcTan\[Sinh\[z\]\] for real z).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= Gudermannian[1.]
Out[1]= 0.865769
```

The same value, for a real argument

```mathematica
In[2]:= ArcTan[Sinh[1.]]
Out[2]= 0.865769
```

The defining integral

```mathematica
In[3]:= NIntegrate[Sech[t], {t, 0, 1}]
Out[3]= 0.865769
```

```mathematica
In[4]:= Gudermannian[0]
Out[4]= 0
```

The limit at infinity

```mathematica
In[5]:= Gudermannian[Infinity]
Out[5]= 1/2 Pi
```

An odd function

```mathematica
In[6]:= Gudermannian[{-1., 0., 1.}]
Out[6]= {-0.865769, 0.0, 0.865769}
```

```mathematica
In[7]:= N[Gudermannian[1], 30]
Out[7]= 0.865769483239658624289601846192

In[8]:= Gudermannian[1. + I]
Out[8]= 1.13986 + 0.611695*I

In[9]:= D[Gudermannian[x], x]
Out[9]= Sech[x]
```

Mercator map: the ordinate ArcSinh[Tan[lat]] back to the latitude

```mathematica
In[10]:= N[Gudermannian[ArcSinh[Tan[40 Degree]]]/Degree]
Out[10]= 40.0
```

```mathematica
In[11]:= InverseGudermannian[Gudermannian[0.7]]
Out[11]= 0.7
```

## Implementation notes

**Algorithm.** `builtin_gudermannian` first answers `Infinity` with `Pi/2`, then uses the evaluation scheme `sx_unary`:

1. A machine real goes to `sfx_gudermannian_r`, which computes `2 atan(tanh(x/2))`. This form cannot overflow, unlike `atan(sinh(x))`.
2. Every other inexact number, including a machine complex number, is given to the template `2 ArcTan[Tanh[x/2]]` and takes its precision and branches from those heads.
3. An exact number is given to the same template. The result is kept only when neither `ArcTan` nor `Tanh` is left in it. In practice this closes `Gudermannian[0] = 0`.

The derivative rule is `Sech[z]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. There is no complex machine kernel, so a complex array is evaluated element by element. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [InverseGudermannian](../../elementary-functions/InverseGudermannian/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §4.23(viii) (the Gudermannian function).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_series_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series_dispatch.c)

## Notes & additional examples

### Notes

`Gudermannian[z]` is `2 ArcTan[Tanh[z/2]]`. For real `z` it equals `ArcTan[Sinh[z]]` and the integral of `Sech` from 0 to `z`. It relates circular and hyperbolic functions without complex numbers: `Sin[Gudermannian[x]] = Tanh[x]` and `Cos[Gudermannian[x]] = Sech[x]`.

- Real values lie strictly between `-Pi/2` and `Pi/2`.
- An exact nonzero argument such as `Gudermannian[1]` stays symbolic. Use `N` for the value.
- At `Infinity` and `-Infinity` the values are `Pi/2` and `-Pi/2`.
- See also: `InverseGudermannian`, `Sech`.
