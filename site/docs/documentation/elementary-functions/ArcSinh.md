# ArcSinh

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcSinh[z]`**

gives the inverse hyperbolic sine of z, Log\[z + Sqrt\[z^2 + 1\]\]; branch cuts along the imaginary axis outside (-I, I).

<details>
<summary>Notes</summary>

ArcSinh is Listable.

</details>

## Examples (15)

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

### Applications (7)

Exact values; an imaginary argument goes through ArcSin

```mathematica
In[9]:= {ArcSinh[0], ArcSinh[I], ArcSinh[I/2], ArcSinh[Infinity]}
Out[9]= {0, (1/2*I) Pi, (1/6*I) Pi, Infinity}
```

The value Log[1 + Sqrt[2]] to 30 digits

```mathematica
In[10]:= N[ArcSinh[1], 30]
Out[10]= 0.881373587019543025232609324980
```

A packed machine-real list stays real and packed

```mathematica
In[11]:= ArcSinh[Range[-2., 2., 1.]]
Out[11]= {-1.44364, -0.881374, 0.0, 0.881374, 1.44364}
```

A complex machine argument

```mathematica
In[12]:= ArcSinh[1.5 + 2. I]
Out[12]= 1.60041 + 0.887765*I
```

On the imaginary-axis cut the function stays odd

```mathematica
In[13]:= N[{ArcSinh[2 I], ArcSinh[-2 I]}]
Out[13]= {1.31696 + 1.5708*I, -1.31696 - 1.5708*I}
```

The derivative; only the forward-of-inverse composition folds

```mathematica
In[14]:= {D[ArcSinh[x], x], Sinh[ArcSinh[x]], ArcSinh[Sinh[x]]}
Out[14]= {1/Sqrt[1 + x^2], x, ArcSinh[Sinh[x]]}
```

An elementary antiderivative

```mathematica
In[15]:= Integrate[ArcSinh[x], x]
Out[15]= -Sqrt[1 + x^2] + x ArcSinh[x]
```

## Implementation notes

**Algorithm.** `builtin_arcsinh` (`src/hyperbolic.c`) tries, in order: an `Interval` argument through `interval_apply_function`; `odd_fold` (`ArcSinh[-x] = -ArcSinh[x]` for a superficially negative argument); `hyp_i_fold(arg, "ArcSin", +1)`, the principal-branch bridge `ArcSinh[I y] = I ArcSin[y]`, which is how `ArcSinh[I/2]` reaches `I Pi/6` through the exact `ArcSin` table; and the special points `0`, `Infinity` and `ComplexInfinity`. An arbitrary-precision real goes to `mpfr_asinh` through `numeric_mpfr_apply_unary`, an arbitrary-precision complex to `mpfr_complex_asinh` (`src/numeric_complex.c`). A machine argument calls `mth_asinh_machine_z` (`src/mth_machine_elem.h`): libm `asinh` for a real argument, C99 `casinh` otherwise, with `mth_imag_cut_side` choosing the side of the imaginary-axis cut `|Im z| > 1` so the function stays odd there.

**Data structures.** Plain `Expr` trees. The packed and `NDArray` kernel is `NDKU_ArcSinh`, declared by `UK_CLOSED(ArcSinh, asinh(x), mth_asinh_machine_z(z))` in `src/ndkernels.c` and registered with `REG_U`. A real buffer stays real and packed. `Compile[]` reaches the same descriptor through `try_kernel` (`src/compile/compile_emit_mathfn.c`), so the scalar, packed, `NDArray` and compiled answers come from one helper.

**Complexity / limits.** Each element costs one libm or C99 complex call; arbitrary precision costs one MPFR evaluation at the argument's precision. Exact closed forms exist only where the `ArcSin` bridge finds one (an imaginary argument with an exact `ArcSin` value) or at the special points. `ArcSinh[Sinh[x]]` is not folded, because it equals `x` only on the strip `|Im x| < Pi/2`.

- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcSinh` is real on the whole real line. `ArcCosh` is real for `x >= 1`, and `ArcTanh` for `-1 < x < 1`. Elsewhere the result is complex. Each cut is approached from the side the definition gives: `ArcCosh[-2.]` is `1.31696 + 3.14159 I`, `ArcTanh[2.]` is `0.549306 - 1.5708 I`, and `ArcSinh` and `ArcTanh` stay odd on their cuts.
- **Exact values.** `ArcSinh[0] = ArcTanh[0] = ArcCosh[1] = 0`. An imaginary argument goes through the circular inverse: `ArcSinh[I y]` is `I ArcSin[y]`, and `ArcTanh[I y]` is `I ArcTan[y]`. An exact `x` in `[-1, 1)` with an exact `ArcCos` gives `ArcCosh[x] = I ArcCos[x]`.
- **Poles and infinities.** `ArcTanh[+-1] = +-Infinity`, `ArcTanh[Infinity] = -I Pi/2`, `ArcSinh[Infinity] = ArcCosh[Infinity] = Infinity`, and `ArcSinh[ComplexInfinity] = ArcCosh[ComplexInfinity] = ComplexInfinity`. `ArcTanh[ComplexInfinity]` stays unevaluated, because the limit depends on the direction.
- **No inverse folding.** `ArcSinh[Sinh[x]]` and its siblings stay as written, since they equal `x` only on a strip. The forward compositions do fold (`Sinh[ArcSinh[x]]` is `x`).
- **Buffers and Compile.** `ArcSinh` has a real-closed ND kernel, so a real packed list stays real and packed. `ArcCosh` and `ArcTanh` have escaping kernels, whose output turns complex when any element leaves the real domain. `Compile[]` lowers all three at scalar and array shapes. The scalar, packed and compiled answers agree.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcCosh](../../elementary-functions/ArcCosh/), [ArcTanh](../../elementary-functions/ArcTanh/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [ArcCos](../../elementary-functions/ArcCos/)

- W. Kahan, "Branch cuts for complex elementary functions, or much ado about nothing's sign bit", in *The State of the Art in Numerical Analysis* (Oxford, 1987).
- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_power_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_power_series.c)
- Tests: [`tests/test_audit_simplification.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_simplification.c)
- Tests: [`tests/test_bronstein_completeness.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_completeness.c)

## Notes & additional examples

### Notes

- `ArcSinh[z]` is the principal inverse hyperbolic sine, `Log[z + Sqrt[z^2 + 1]]`. It is real on the whole real line. The branch cuts are the imaginary-axis rays `|Im z| > 1`, and the function stays odd on them (`N[ArcSinh[2 I]]` is `1.31696 + 1.5708 I`).
- Exact values: `ArcSinh[0] = 0`, `ArcSinh[Infinity] = Infinity`, `ArcSinh[ComplexInfinity] = ComplexInfinity`, and an imaginary argument maps to `I ArcSin[y]`, so `ArcSinh[I/2]` is `I Pi/6`. Real arguments other than `0` stay symbolic.
- `Sinh[ArcSinh[x]]` folds to `x`. `ArcSinh[Sinh[x]]` does not, since that holds only for `|Im x| < Pi/2`.
- Scalar, packed list, `NDArray` and `Compile[]` share one machine helper, so the surfaces agree. A real packed list stays real and packed.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
