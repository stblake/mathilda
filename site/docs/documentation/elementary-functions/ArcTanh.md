# ArcTanh

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcTanh[z]`**

gives the inverse hyperbolic tangent of z, (Log\[1 + z\] - Log\[1 - z\])/2; branch cuts along the real axis outside (-1, 1).

<details>
<summary>Notes</summary>

ArcTanh is Listable.

</details>

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= {ArcSinh[0], ArcSinh[I/2], ArcCosh[0], ArcCosh[1/2], ArcTanh[1], ArcTanh[I], ArcTanh[Infinity]}
Out[1]= {0, (1/6*I) Pi, (1/2*I) Pi, (1/3*I) Pi, Infinity, (1/4*I) Pi, (-1/2*I) Pi}

In[2]:= N[{ArcSinh[1], ArcCosh[2], ArcTanh[1/2]}, 20]
Out[2]= {0.88137358701954302523, 1.3169578969248167086, 0.54930614433405484570}

In[3]:= N[ArcCosh[2 + I], 20]
Out[3]= 1.4693517443681852733 + 0.50735630321714456304*I
```

### Scope (5)

```mathematica
In[4]:= ArcSinh[Range[-2., 2., 1.]]
Out[4]= {-1.44364, -0.881374, 0.0, 0.881374, 1.44364}

In[5]:= ArcCosh[{1., 2., 0.5, -2.}]
Out[5]= {0.0, 1.31696, 0.0 + 1.0472*I, 1.31696 + 3.14159*I}

In[6]:= ArcTanh[{0.5, 2., -2.}]
Out[6]= {0.549306, 0.549306 - 1.5708*I, -0.549306 + 1.5708*I}

In[7]:= {ArcSinh[1.5 + 2. I], ArcCosh[2. + 1. I], ArcTanh[0.5 + 1. I]}
Out[7]= {1.60041 + 0.887765*I, 1.46935 + 0.507356*I, 0.238878 + 0.847576*I}

In[8]:= {D[ArcSinh[x], x], D[ArcCosh[x], x], D[ArcTanh[x], x]}
Out[8]= {1/Sqrt[1 + x^2], 1/(Sqrt[-1 + x] Sqrt[1 + x]), 1/(1 - x^2)}
```

### Applications (8)

Poles at +-1 and the limit at Infinity

```mathematica
In[9]:= {ArcTanh[0], ArcTanh[1], ArcTanh[-1], ArcTanh[I], ArcTanh[Infinity]}
Out[9]= {0, Infinity, -Infinity, (1/4*I) Pi, (-1/2*I) Pi}
```

The value Log[3]/2 to 30 digits

```mathematica
In[10]:= N[ArcTanh[1/2], 30]
Out[10]= 0.549306144334054845697622618461
```

A packed machine-real list inside the real domain

```mathematica
In[11]:= ArcTanh[Range[-0.75, 0.75, 0.25]]
Out[11]= {-0.972955, -0.549306, -0.255413, 0.0, 0.255413, 0.549306, 0.972955}
```

Off (-1, 1) the value is complex: below the cut for x > 1, above it for x < -1

```mathematica
In[12]:= ArcTanh[{2., -2.}]
Out[12]= {0.549306 - 1.5708*I, -0.549306 + 1.5708*I}
```

The exact argument gives the same side

```mathematica
In[13]:= N[ArcTanh[2], 20]
Out[13]= 0.54930614433405484570 - 1.5707963267948966192*I
```

A complex argument

```mathematica
In[14]:= ArcTanh[0.5 + 1. I]
Out[14]= 0.238878 + 0.847576*I
```

The odd power series

```mathematica
In[15]:= Series[ArcTanh[x], {x, 0, 7}]
Out[15]= x + 1/3 x^3 + 1/5 x^5 + 1/7 x^7 + O[x]^8
```

The logarithmic form

```mathematica
In[16]:= TrigToExp[ArcTanh[x]]
Out[16]= -1/2 Log[1 - x] + 1/2 Log[1 + x]
```

## Implementation notes

**Algorithm.** `builtin_arctanh` (`src/hyperbolic.c`): `Interval` arguments go through `interval_apply_function`. Then `odd_fold`, and `hyp_i_fold(arg, "ArcTan", +1)` for `ArcTanh[I y] = I ArcTan[y]`, which gives `ArcTanh[I] = I Pi/4` through the exact `ArcTan` table. The special values are `ArcTanh[0] = 0`, `ArcTanh[1] = Infinity` (a pole; `-1` reaches `-Infinity` through the odd fold) and `ArcTanh[Infinity] = -I Pi/2` (`half_i_pi(-1)`). `ComplexInfinity` is left alone because the limit depends on the direction. MPFR arguments use `mpfr_atanh`, or `mpfr_complex_atanh` off `(-1, 1)`. The complex form avoids cancellation by computing `Log[((1+a)^2 + b^2)/((1-a)^2 + b^2)]/4`. A machine argument calls C99 `catanh`. On the cut `x > 1` the imaginary sign is flipped so the value is the lower side, `-I Pi/2`, matching the MPFR path.

**Data structures.** `Expr` trees. The buffer kernel is `NDKU_ArcTanh = UK_ESC_FLIP(ArcTanh, catanh(z))` in `src/ndkernels.c`, an escaping complex-only kernel that applies the same `x > 1` flip. `Compile[]` lowers through that descriptor.

**Complexity / limits.** One `catanh` or one MPFR call per value. At `+-1.` the kernel produces an infinity, which the pole rule in `src/infinity_rules.c` turns into the exact call's answer, `Infinity` or `-Infinity`. A list containing `+-1.` therefore ends up unpacked.

- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcSinh` is real on the whole real line. `ArcCosh` is real for `x >= 1`, and `ArcTanh` for `-1 < x < 1`. Elsewhere the result is complex. Each cut is approached from the side the definition gives: `ArcCosh[-2.]` is `1.31696 + 3.14159 I`, `ArcTanh[2.]` is `0.549306 - 1.5708 I`, and `ArcSinh` and `ArcTanh` stay odd on their cuts.
- **Exact values.** `ArcSinh[0] = ArcTanh[0] = ArcCosh[1] = 0`. An imaginary argument goes through the circular inverse: `ArcSinh[I y]` is `I ArcSin[y]`, and `ArcTanh[I y]` is `I ArcTan[y]`. An exact `x` in `[-1, 1)` with an exact `ArcCos` gives `ArcCosh[x] = I ArcCos[x]`.
- **Poles and infinities.** `ArcTanh[+-1] = +-Infinity`, `ArcTanh[Infinity] = -I Pi/2`, `ArcSinh[Infinity] = ArcCosh[Infinity] = Infinity`, and `ArcSinh[ComplexInfinity] = ArcCosh[ComplexInfinity] = ComplexInfinity`. `ArcTanh[ComplexInfinity]` stays unevaluated, because the limit depends on the direction.
- **No inverse folding.** `ArcSinh[Sinh[x]]` and its siblings stay as written, since they equal `x` only on a strip. The forward compositions do fold (`Sinh[ArcSinh[x]]` is `x`).
- **Buffers and Compile.** `ArcSinh` has a real-closed ND kernel, so a real packed list stays real and packed. `ArcCosh` and `ArcTanh` have escaping kernels, whose output turns complex when any element leaves the real domain. `Compile[]` lowers all three at scalar and array shapes. The scalar, packed and compiled answers agree.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcSinh](../../elementary-functions/ArcSinh/), [ArcCosh](../../elementary-functions/ArcCosh/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [ArcCos](../../elementary-functions/ArcCos/)

- W. Kahan, "Branch cuts for complex elementary functions, or much ado about nothing's sign bit", in *The State of the Art in Numerical Analysis* (Oxford, 1987).
- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_bronstein_general_integrate.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_general_integrate.c)
- Tests: [`tests/test_bronstein_phase5.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_phase5.c)

## Notes & additional examples

### Notes

- `ArcTanh[z] = (Log[1 + z] - Log[1 - z])/2` is real on `(-1, 1)`. The branch cuts are the real rays `|x| > 1`. For `x > 1` the value lies below the cut (`-I Pi/2`), and for `x < -1` above it (`+I Pi/2`), so the function stays odd. The machine, `N` and MPFR paths agree on this.
- Exact values: `ArcTanh[0] = 0`, `ArcTanh[+-1] = +-Infinity` (poles), `ArcTanh[Infinity] = -I Pi/2`, and `ArcTanh[I y]` gives `I ArcTan[y]` (`ArcTanh[I] = I Pi/4`). `ArcTanh[ComplexInfinity]` is left unevaluated, because the limit depends on the direction.
- `ArcTanh[1.]` is `Infinity`, the same answer as the exact call, so a list containing `+-1.` cannot stay packed.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
