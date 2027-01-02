# Haversine

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Haversine[z]`**

gives the haversine function Sin\[z/2\]^2 = (1 - Cos\[z\])/2.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Exact at the angles where the sine closes

```mathematica
In[1]:= Haversine[Pi/3]
Out[1]= 1/4
```

Threads over lists

```mathematica
In[2]:= Haversine[{0, Pi/2, Pi}]
Out[2]= {0, 1/2, 1}
```

A machine number

```mathematica
In[3]:= Haversine[0.5]
Out[3]= 0.0612087
```

Thirty digits

```mathematica
In[4]:= N[Haversine[1], 30]
Out[4]= 0.229848847065930141299531696279
```

No cancellation near 0, unlike the cosine form

```mathematica
In[5]:= {Haversine[1.0*^-9], (1 - Cos[1.0*^-9])/2}
Out[5]= {2.5*^-19, 0.0}
```

Complex arguments

```mathematica
In[6]:= Haversine[1. + 2. I]
Out[6]= -0.516362 + 1.52595*I
```

```mathematica
In[7]:= D[Haversine[x], x]
Out[7]= 1/2 Sin[x]

In[8]:= Series[Haversine[x], {x, 0, 6}]
Out[8]= 1/4 x^2 - 1/48 x^4 + 1/1440 x^6 + O[x]^7

In[9]:= {lat1, lon1, lat2, lon2} = {51.5, -0.13, 48.86, 2.35} Degree;

In[10]:= h = Haversine[lat2 - lat1] + Cos[lat1] Cos[lat2] Haversine[lon2 - lon1];
```

Great-circle distance from London to Paris in km, by the haversine formula

```mathematica
In[11]:= 6371 InverseHaversine[h]
Out[11]= 342.53
```

## Implementation notes

**Algorithm.** `builtin_haversine` uses the evaluation scheme `sx_unary`, which tries three routes in order:

1. A machine real goes to `sfx_haversine_r`, which squares `sin(x/2)`. The form `(1 - cos x)/2` is avoided because it cancels near 0. A machine complex number goes to `sfx_haversine_c`, which squares `sin(x/2) cosh(y/2) + i cos(x/2) sinh(y/2)`.
2. Any other inexact number is given to the template `Sin[x/2]^2`, so an arbitrary-precision argument is evaluated by `Sin` at its own precision.
3. An exact number is given to the same template. The result is kept only when no `Sin` or `Cos` is left in it; otherwise the call stays unevaluated.

A symbolic argument is returned unevaluated. The derivative rule, `Sin[z]/2`, is in the derivative code.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. Very large imaginary parts overflow the machine helper, which then declines to the template. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [InverseHaversine](../../elementary-functions/InverseHaversine/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_series_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series_dispatch.c)

## Notes & additional examples

### Notes

`Haversine[z]` is `Sin[z/2]^2`, which equals `(1 - Cos[z])/2`. The argument is in radians.

- A symbolic argument, and an exact one whose sine has no closed form, stays unevaluated.
- On the real line the value lies between 0 and 1 and has period 2 Pi.
- `Integrate` does not know this head. Write `Sin[x/2]^2` to integrate it.
- See also: `InverseHaversine`, `Sin`.
