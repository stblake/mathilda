# ArcCsch

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcCsch[z]`**

gives the inverse hyperbolic cosecant of z, ArcSinh\[1/z\].

<details>
<summary>Notes</summary>

ArcCsch is Listable.

</details>

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= {ArcCoth[0], ArcCoth[1], ArcCoth[I], ArcSech[0], ArcSech[2], ArcSech[-2], ArcCsch[0], ArcCsch[2 I], ArcCsch[Infinity]}
Out[1]= {(1/2*I) Pi, Infinity, (-1/4*I) Pi, Infinity, (1/3*I) Pi, (2/3*I) Pi, ComplexInfinity, (-1/6*I) Pi, 0}

In[2]:= N[{ArcCoth[2], ArcSech[1/2], ArcCsch[1]}, 20]
Out[2]= {0.54930614433405484570, 1.3169578969248167086, 0.88137358701954302523}
```

### Scope (5)

```mathematica
In[3]:= ArcCoth[{-3., -0.5, 0.5, 2.}]
Out[3]= {-0.346574, -0.549306 + 1.5708*I, 0.549306 - 1.5708*I, 0.549306}

In[4]:= ArcSech[{0.5, 1., 2., -0.5}]
Out[4]= {1.31696, 0.0, 0.0 + 1.0472*I, 1.31696 + 3.14159*I}

In[5]:= ArcCsch[Range[0.5, 2., 0.5]]
Out[5]= {1.44364, 0.881374, 0.625145, 0.481212}

In[6]:= {ArcCoth[1. + 1. I], ArcSech[0.5 + 0.5 I], ArcCsch[1. + 1. I]}
Out[6]= {0.402359 - 0.553574*I, 1.06128 - 0.904557*I, 0.530638 - 0.452278*I}

In[7]:= {D[ArcCoth[x], x], D[ArcSech[x], x], D[ArcCsch[x], x]}
Out[7]= {1/(1 - x^2), -1/(Sqrt[-1 + 1/x] Sqrt[1 + 1/x] x^2), -1/(Sqrt[1 + 1/x^2] x^2)}
```

### Applications (6)

Exact values and the odd fold

```mathematica
In[8]:= {ArcCsch[0], ArcCsch[Infinity], ArcCsch[I], ArcCsch[2 I], ArcCsch[-x]}
Out[8]= {ComplexInfinity, 0, (-1/2*I) Pi, (-1/6*I) Pi, -ArcCsch[x]}
```

Equals ArcSinh[1]

```mathematica
In[9]:= N[ArcCsch[1], 30]
Out[9]= 0.881373587019543025232609324980
```

A packed machine-real list stays real and packed

```mathematica
In[10]:= ArcCsch[Range[0.5, 2.5, 0.5]]
Out[10]= {1.44364, 0.881374, 0.625145, 0.481212, 0.390035}
```

A complex argument

```mathematica
In[11]:= ArcCsch[1. + 1. I]
Out[11]= 0.530638 - 0.452278*I
```

The derivative

```mathematica
In[12]:= D[ArcCsch[x], x]
Out[12]= -1/(Sqrt[1 + 1/x^2] x^2)
```

The logarithmic form

```mathematica
In[13]:= TrigToExp[ArcCsch[x]]
Out[13]= Log[Sqrt[1 + 1/x^2] + 1/x]
```

## Implementation notes

**Algorithm.** `builtin_arccsch` (`src/hyperbolic.c`) treats `ArcCsch[z]` as `ArcSinh[1/z]`. It applies `odd_fold`, then `hyp_i_fold(arg, "ArcCsc", -1)` (`ArcCsch[I y] = -I ArcCsc[y]`, which gives `ArcCsch[I] = -I Pi/2` and `ArcCsch[2 I] = -I Pi/6` from the exact `ArcCsc` table). Every infinity gives `0`, and `ArcCsch[0]` is `ComplexInfinity`. An MPFR real uses `mpfr_asinh_recip_op` (`asinh(1/x)` at the input's precision), and an MPFR complex uses `mpfr_complex_acsch`. A machine argument calls `mth_acsch_machine_z` (`src/mth_machine_elem.h`): `asinh(1/x)` for real `x`, and otherwise `mth_asinh_machine_z(1/z)` with its imaginary-cut side rule.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(ArcCsch, asinh(1.0 / x), mth_acsch_machine_z(z))` in `src/ndkernels.c`. It is real-closed, so a real packed buffer stays real and packed. `Compile[]` lowers through it.

**Complexity / limits.** One reciprocal and one `asinh` per element. The value is real on the whole real line except `0`. It decays like `1/x`, so the kernel is not on the no-check lane list: a huge argument can underflow, and that lane is checked.

- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcCoth` is real for `|x| > 1`, `ArcSech` on `(0, 1]`, and `ArcCsch` on the real line except `0`. `ArcCoth` inside `(-1, 1)` has imaginary part `-+ Pi/2`. `ArcSech` is purely imaginary on `(1, Infinity)` and has imaginary part `Pi` on `(-Infinity, 0)`. Machine, `N` and MPFR evaluation agree on the side of each cut.
- **Exact values.** `ArcCoth[0] = I Pi/2`, `ArcCoth[+-1] = +-Infinity`, `ArcSech[0] = Infinity`, `ArcSech[1] = 0` and `ArcCsch[0] = ComplexInfinity`. At every infinity `ArcCoth` and `ArcCsch` give `0`, and `ArcSech` gives `I Pi/2`. An exact rational or algebraic number whose `ArcCosh[1/z]` has a closed form gives an exact `ArcSech` (`ArcSech[-2]` is `2 I Pi/3`, `ArcSech[Sqrt[2]]` is `I Pi/4`, `ArcSech[2/Sqrt[3]]` is `I Pi/6`, `ArcSech[-Sqrt[2]]` is `3 I Pi/4`, as in the reference). `ArcCosh[I]` and `ArcSech[I]` stay unevaluated, as they do in the reference (`ArcSinh[I] = I Pi/2`, `ArcTanh[I] = I Pi/4`, `ArcCoth[I] = -I Pi/4`, `ArcCsch[I] = -I Pi/2` are exact in both). Imaginary arguments go to the circular twins: `ArcCoth[I y]` is `-I ArcCot[y]`, and `ArcCsch[I y]` is `-I ArcCsc[y]`.
- **Arbitrary precision.** A real `ArcCoth` argument is computed as `sign(x) log1p(2/(|x| - 1))/2`, and a real `ArcSech` argument with a `log1p` of an uncancelled sum. Neither forms `1/x`, so accuracy is kept next to `x = +-1`.
- **Buffers and Compile.** `ArcCsch` has a real-closed ND kernel. `ArcCoth` and `ArcSech` have escaping kernels that apply the same cut sides. `Compile[]` lowers all three at scalar and array shapes.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcCoth](../../elementary-functions/ArcCoth/), [ArcSech](../../elementary-functions/ArcSech/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Pi](../../mathematical-constants/Pi/), [N](../../arithmetic/N/)

- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_audit_power_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_power_series.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

## Notes & additional examples

### Notes

- `ArcCsch[z]` is `ArcSinh[1/z]`. It is real on the whole real line except at `0`, odd, and decays like `1/x`.
- Exact values: `ArcCsch[0] = ComplexInfinity`, `0` at every infinity, and an imaginary argument gives `-I ArcCsc[y]` (`ArcCsch[I] = -I Pi/2`, `ArcCsch[2 I] = -I Pi/6`). `ArcCsch[1]` stays symbolic. Its value is `ArcSinh[1] = Log[1 + Sqrt[2]]`.
- A real packed list stays real and packed. The scalar, packed and `Compile[]` paths share one machine helper.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
