# ArcCosh

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcCosh[z]`**

gives the inverse hyperbolic cosine of z; branch cut along the real axis to the left of 1.

<details>
<summary>Notes</summary>

ArcCosh is Listable.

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

On [-1, 1) the value is I ArcCos[x]

```mathematica
In[9]:= {ArcCosh[1], ArcCosh[0], ArcCosh[1/2], ArcCosh[-1], ArcCosh[Infinity]}
Out[9]= {0, (1/2*I) Pi, (1/3*I) Pi, I Pi, Infinity}
```

Real for x > 1

```mathematica
In[10]:= N[ArcCosh[2], 30]
Out[10]= 1.31695789692481670862504634731
```

The result turns complex below 1

```mathematica
In[11]:= ArcCosh[{1., 2., 10., 0.5, -2.}]
Out[11]= {0.0, 1.31696, 2.99322, 0.0 + 1.0472*I, 1.31696 + 3.14159*I}
```

Exact N and machine agree on the side of the cut

```mathematica
In[12]:= {N[ArcCosh[-2]], ArcCosh[-2.]}
Out[12]= {1.31696 + 3.14159*I, 1.31696 + 3.14159*I}
```

A complex argument at 30 digits

```mathematica
In[13]:= N[ArcCosh[2 + I], 30]
Out[13]= 1.46935174436818527325584431736 + 0.507356303217144563041829694550*I
```

The same at machine precision

```mathematica
In[14]:= ArcCosh[2. + 1. I]
Out[14]= 1.46935 + 0.507356*I
```

The derivative

```mathematica
In[15]:= D[ArcCosh[x], x]
Out[15]= 1/(Sqrt[-1 + x] Sqrt[1 + x])
```

## Implementation notes

**Algorithm.** `builtin_arccosh` (`src/hyperbolic.c`): `ArcCosh[1] = 0`; then, for an exact real `x` with `-1 <= x < 1` (its machine value found by `numeric_machine_value` or `numericalize_machine_unplanned`), it evaluates `ArcCos[x]` and, when that has a closed form, returns `I ArcCos[x]`. This gives `ArcCosh[0] = I Pi/2`, `ArcCosh[1/2] = I Pi/3` and `ArcCosh[-1] = I Pi`. `Infinity` maps to `Infinity` and `ComplexInfinity` to `ComplexInfinity`. An arbitrary-precision real in `[-1, 1)` is computed as `Complex[0, mpfr_acos(x)]`, so the real part is an exact `0`. Other MPFR arguments use `mpfr_acosh` or `mpfr_complex_acosh`, which takes the cancellation-free form built from `Sqrt[z - 1]` and `Sqrt[z + 1]`. A machine argument calls C99 `cacosh` directly, and the result is real only for a real argument `>= 1`.

**Data structures.** `Expr` trees. The buffer kernel is `NDKU_ArcCosh = UK_ESC(ArcCosh, cacosh(z))` in `src/ndkernels.c`. It is an *escaping* kernel: it has only a complex arm, and the engine promotes the output dtype to complex as soon as one element leaves the real axis. `Compile[]` lowers through the same descriptor, so its result type is `Complex` even for a real argument.

**Complexity / limits.** One `cacosh` per element, or one MPFR call. The branch cut is the real axis `x < 1`, approached from above, so `ArcCosh[-2.]` is `1.31696 + 3.14159 I`. No exact value is produced for `x > 1` (`ArcCosh[2]` stays symbolic) or for a non-real exact argument.

- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcSinh` is real on the whole real line. `ArcCosh` is real for `x >= 1`, and `ArcTanh` for `-1 < x < 1`. Elsewhere the result is complex. Each cut is approached from the side the definition gives: `ArcCosh[-2.]` is `1.31696 + 3.14159 I`, `ArcTanh[2.]` is `0.549306 - 1.5708 I`, and `ArcSinh` and `ArcTanh` stay odd on their cuts.
- **Exact values.** `ArcSinh[0] = ArcTanh[0] = ArcCosh[1] = 0`. An imaginary argument goes through the circular inverse: `ArcSinh[I y]` is `I ArcSin[y]`, and `ArcTanh[I y]` is `I ArcTan[y]`. An exact `x` in `[-1, 1)` with an exact `ArcCos` gives `ArcCosh[x] = I ArcCos[x]`.
- **Poles and infinities.** `ArcTanh[+-1] = +-Infinity`, `ArcTanh[Infinity] = -I Pi/2`, `ArcSinh[Infinity] = ArcCosh[Infinity] = Infinity`, and `ArcSinh[ComplexInfinity] = ArcCosh[ComplexInfinity] = ComplexInfinity`. `ArcTanh[ComplexInfinity]` stays unevaluated, because the limit depends on the direction.
- **No inverse folding.** `ArcSinh[Sinh[x]]` and its siblings stay as written, since they equal `x` only on a strip. The forward compositions do fold (`Sinh[ArcSinh[x]]` is `x`).
- **Buffers and Compile.** `ArcSinh` has a real-closed ND kernel, so a real packed list stays real and packed. `ArcCosh` and `ArcTanh` have escaping kernels, whose output turns complex when any element leaves the real domain. `Compile[]` lowers all three at scalar and array shapes. The scalar, packed and compiled answers agree.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcSinh](../../elementary-functions/ArcSinh/), [ArcTanh](../../elementary-functions/ArcTanh/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [ArcCos](../../elementary-functions/ArcCos/)

- W. Kahan, "Branch cuts for complex elementary functions, or much ado about nothing's sign bit", in *The State of the Art in Numerical Analysis* (Oxford, 1987).
- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_power_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_power_series.c)
- Tests: [`tests/test_audit_simplification.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_simplification.c)

## Notes & additional examples

### Notes

- `ArcCosh[z]` is the principal inverse hyperbolic cosine, `Log[z + Sqrt[z - 1] Sqrt[z + 1]]`. It is real only for real `z >= 1`. The branch cut is the real axis `x < 1`, and on it the value is taken from above: `ArcCosh[-2.]` is `1.31696 + 3.14159 I`.
- On `[-1, 1)`, an exact argument with an exact `ArcCos` gives `I ArcCos[x]`: `ArcCosh[0] = I Pi/2`, `ArcCosh[1/2] = I Pi/3`, `ArcCosh[-1] = I Pi`. `ArcCosh[2]` stays symbolic.
- A machine list that strays below `1` comes back complex, as in the third example. At arbitrary precision a real `x` in `[-1, 1)` has an exact zero real part.
- `Compile[]` lowers it with result type `Complex`, even for a real argument.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
