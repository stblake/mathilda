# InverseHaversine

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseHaversine[z]`**

gives the inverse haversine 2 ArcSin\[Sqrt\[z\]\].

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The angle whose haversine is 1/4

```mathematica
In[1]:= InverseHaversine[1/4]
Out[1]= 1/3 Pi
```

```mathematica
In[2]:= InverseHaversine[{0, 1/2, 3/4, 1}]
Out[2]= {0, 1/2 Pi, 2/3 Pi, Pi}

In[3]:= InverseHaversine[0.2]
Out[3]= 0.927295
```

Back to the start

```mathematica
In[4]:= Haversine[InverseHaversine[0.2]]
Out[4]= 0.2
```

```mathematica
In[5]:= N[InverseHaversine[1/3], 30]
Out[5]= 1.23095941734077468213492917825
```

Outside 0 to 1 the value is complex

```mathematica
In[6]:= InverseHaversine[2.]
Out[6]= 3.14159 - 1.76275*I
```

```mathematica
In[7]:= D[InverseHaversine[x], x]
Out[7]= 1/(Sqrt[1 - x] Sqrt[x])
```

Symbolic arguments stay

```mathematica
In[8]:= InverseHaversine[x]
Out[8]= InverseHaversine[x]
```

Central angle of a chord of length 1 in the unit circle

```mathematica
In[9]:= chord = 1.; InverseHaversine[(chord/2)^2]
Out[9]= 1.0472
```

```mathematica
In[10]:= N[Pi/3]
Out[10]= 1.0472
```

## Implementation notes

**Algorithm.** `builtin_inversehaversine` uses the evaluation scheme `sx_unary`:

1. A machine real in `[0, 1]` goes to `sfx_inverse_haversine_r`, which computes `2 asin(sqrt(x))`. Outside that interval the helper declines. There is no complex machine helper.
2. Every other inexact number, including a machine complex number and a real outside `[0, 1]`, is given to the template `2 ArcSin[Sqrt[x]]`. The branch is therefore that of `ArcSin` and `Sqrt`, and arbitrary precision comes from them.
3. An exact number is given to the same template. The result is kept only when no `ArcSin` is left in it, so `1/4` gives `Pi/3` and `1/3` stays unevaluated.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. An array with an element outside `[0, 1]` cannot use the real kernel and is evaluated element by element. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Haversine](../../elementary-functions/Haversine/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_series_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series_dispatch.c)

## Notes & additional examples

### Notes

`InverseHaversine[z]` is `2 ArcSin[Sqrt[z]]`. For `0 <= z <= 1` it is the angle in `[0, Pi]` whose haversine is `z`; the result is in radians.

- For other real `z` the value is complex and takes the branch of `ArcSin`.
- `InverseHaversine[Haversine[x]]` is not simplified, because it equals `x` only on `[0, Pi]`.
- Near `z = 1` the inverse is ill conditioned: a small change of `z` moves the angle by the square root of that change.
- See also: `Haversine`, `ArcSin`.
