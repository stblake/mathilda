# InverseGudermannian

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseGudermannian[z]`**

gives the inverse Gudermannian 2 ArcTanh\[Tan\[z/2\]\] (ArcSinh\[Tan\[z\]\] for |z| \< Pi/2).

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= InverseGudermannian[1.]
Out[1]= 1.22619
```

The same value for an angle below Pi/2

```mathematica
In[2]:= ArcSinh[Tan[1.]]
Out[2]= 1.22619
```

The defining integral

```mathematica
In[3]:= NIntegrate[Sec[t], {t, 0, 1}]
Out[3]= 1.22619
```

```mathematica
In[4]:= InverseGudermannian[0]
Out[4]= 0
```

The pole at a right angle

```mathematica
In[5]:= InverseGudermannian[Pi/2]
Out[5]= Infinity
```

```mathematica
In[6]:= N[InverseGudermannian[Pi/4], 30]
Out[6]= 0.881373587019543025232609324980
```

The closed form of the same number

```mathematica
In[7]:= N[Log[1 + Sqrt[2]], 30]
Out[7]= 0.881373587019543025232609324980
```

```mathematica
In[8]:= D[InverseGudermannian[x], x]
Out[8]= Sec[x]
```

Spacing of the parallels on a Mercator map

```mathematica
In[9]:= InverseGudermannian[{0., 30., 60., 80.} Degree]
Out[9]= {0.0, 0.549306, 1.31696, 2.43625}
```

```mathematica
In[10]:= Gudermannian[InverseGudermannian[0.7]]
Out[10]= 0.7
```

## Implementation notes

**Algorithm.** `builtin_inversegudermannian` uses the evaluation scheme `sx_unary`:

1. A machine real with `|x| < Pi/2` goes to `sfx_inverse_gudermannian_r`, which computes `2 atanh(tan(x/2))`. Outside that interval the helper declines.
2. Every other inexact number is given to the template `2 ArcTanh[Tan[x/2]]`. The branch and the arbitrary-precision digits are those of `ArcTanh` and `Tan`.
3. An exact number is given to the same template. The result is kept only when neither `ArcTanh` nor `Tan` is left in it. That closes `0` and `Pi/2` (where the value is `Infinity`) and leaves `Pi/4` unevaluated.

The derivative rule is `Sec[z]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. An array with an element outside the real interval is evaluated element by element. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Gudermannian](../../elementary-functions/Gudermannian/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §4.23(viii) (the Gudermannian function).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
- Tests: [`tests/test_series_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series_dispatch.c)

## Notes & additional examples

### Notes

`InverseGudermannian[z]` is `2 ArcTanh[Tan[z/2]]`. For real `|z| < Pi/2` it equals `ArcSinh[Tan[z]]` and the integral of `Sec` from 0 to `z`. The argument is an angle in radians. In map making it is the ordinate of latitude `z` in the Mercator projection.

- Outside `-Pi/2 < z < Pi/2` the value is complex and takes the branch of `ArcTanh`.
- Exact angles other than 0 and `Pi/2` stay symbolic. Use `N` for the value.
- See also: `Gudermannian`, `Sec`.
