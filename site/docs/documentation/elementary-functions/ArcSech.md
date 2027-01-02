# ArcSech

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcSech[z]`**

gives the inverse hyperbolic secant of z, ArcCosh\[1/z\].

<details>
<summary>Notes</summary>

ArcSech is Listable.

</details>

## Examples (14)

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

### Applications (7)

Exact values through ArcCosh[1/z]

```mathematica
In[8]:= {ArcSech[1], ArcSech[0], ArcSech[-1], ArcSech[2], ArcSech[-2], ArcSech[Infinity]}
Out[8]= {0, Infinity, I Pi, (1/3*I) Pi, (2/3*I) Pi, (1/2*I) Pi}
```

Equals ArcCosh[2]

```mathematica
In[9]:= N[ArcSech[1/2], 30]
Out[9]= 1.31695789692481670862504634731
```

Real only on (0, 1]

```mathematica
In[10]:= ArcSech[{0.25, 0.5, 1., 2., -0.5}]
Out[10]= {2.06344, 1.31696, 0.0, 0.0 + 1.0472*I, 1.31696 + 3.14159*I}
```

A complex argument

```mathematica
In[11]:= ArcSech[0.5 + 0.5 I]
Out[11]= 1.06128 - 0.904557*I
```

A complex argument at 25 digits

```mathematica
In[12]:= N[ArcSech[3 - I], 25]
Out[12]= 0.1045814988393704120937983 + 1.267815219447288264104322*I
```

The derivative

```mathematica
In[13]:= D[ArcSech[x], x]
Out[13]= -1/(Sqrt[-1 + 1/x] Sqrt[1 + 1/x] x^2)
```

The logarithmic form

```mathematica
In[14]:= TrigToExp[ArcSech[x]]
Out[14]= Log[Sqrt[-1 + 1/x] Sqrt[1 + 1/x] + 1/x]
```

## Implementation notes

**Algorithm.** `builtin_arcsech` (`src/hyperbolic.c`) treats `ArcSech[z]` as `ArcCosh[1/z]`. `ArcSech[1] = 0`. `ArcSech[0] = Infinity`, because the real part of `Log[2/z]` grows without bound. Every infinity gives `I Pi/2`. For an exact integer or rational it evaluates `ArcCosh[1/z]` and keeps the result if no `ArcCosh` remains (`hyp_mentions_head`): `ArcSech[2] = I Pi/3`, `ArcSech[-2] = 2 I Pi/3`, `ArcSech[-1] = I Pi`. An MPFR real in `(0, 1]` uses `mpfr_acosh_recip_op`, `log1p((1 - x + sqrt((1 - x)(1 + x)))/x)`, with no cancelling sum and no rounded `1/x`. Other MPFR values use `mpfr_complex_asech`. A machine real takes `cacosh((1/x) + 0 I)`, keeping a +0 imaginary part so a negative `x` stays on the same side of the cut as `ArcCosh[1/x]`.

**Data structures.** `Expr` trees. The buffer kernel is the escaping `NDKU_ArcSech` in `src/ndkernels.c`, which uses the same real-reciprocal expression. It is on the `ND_LANE_RANGE_U` list, because `ArcSech[1.] = 0.` is a genuine zero from a nonzero argument. `Compile[]` lowers through the descriptor.

**Complexity / limits.** One reciprocal and one `cacosh` per element. The value is real only on `(0, 1]`. On `(1, Infinity)` it is purely imaginary, and on `(-Infinity, 0)` it has an imaginary part `Pi`.

- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcCoth` is real for `|x| > 1`, `ArcSech` on `(0, 1]`, and `ArcCsch` on the real line except `0`. `ArcCoth` inside `(-1, 1)` has imaginary part `-+ Pi/2`. `ArcSech` is purely imaginary on `(1, Infinity)` and has imaginary part `Pi` on `(-Infinity, 0)`. Machine, `N` and MPFR evaluation agree on the side of each cut.
- **Exact values.** `ArcCoth[0] = I Pi/2`, `ArcCoth[+-1] = +-Infinity`, `ArcSech[0] = Infinity`, `ArcSech[1] = 0` and `ArcCsch[0] = ComplexInfinity`. At every infinity `ArcCoth` and `ArcCsch` give `0`, and `ArcSech` gives `I Pi/2`. An exact rational or algebraic number whose `ArcCosh[1/z]` has a closed form gives an exact `ArcSech` (`ArcSech[-2]` is `2 I Pi/3`, `ArcSech[Sqrt[2]]` is `I Pi/4`, `ArcSech[2/Sqrt[3]]` is `I Pi/6`, `ArcSech[-Sqrt[2]]` is `3 I Pi/4`, as in the reference). `ArcCosh[I]` and `ArcSech[I]` stay unevaluated, as they do in the reference (`ArcSinh[I] = I Pi/2`, `ArcTanh[I] = I Pi/4`, `ArcCoth[I] = -I Pi/4`, `ArcCsch[I] = -I Pi/2` are exact in both). Imaginary arguments go to the circular twins: `ArcCoth[I y]` is `-I ArcCot[y]`, and `ArcCsch[I y]` is `-I ArcCsc[y]`.
- **Arbitrary precision.** A real `ArcCoth` argument is computed as `sign(x) log1p(2/(|x| - 1))/2`, and a real `ArcSech` argument with a `log1p` of an uncancelled sum. Neither forms `1/x`, so accuracy is kept next to `x = +-1`.
- **Buffers and Compile.** `ArcCsch` has a real-closed ND kernel. `ArcCoth` and `ArcSech` have escaping kernels that apply the same cut sides. `Compile[]` lowers all three at scalar and array shapes.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcCoth](../../elementary-functions/ArcCoth/), [ArcCsch](../../elementary-functions/ArcCsch/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Pi](../../mathematical-constants/Pi/), [N](../../arithmetic/N/)

- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_audit_power_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_power_series.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

## Notes & additional examples

### Notes

- `ArcSech[z]` is `ArcCosh[1/z]`. It is real only on `(0, 1]`, purely imaginary on `(1, Infinity)` (`ArcSech[2.]` is `1.0472 I`), and has imaginary part `Pi` on `(-Infinity, 0)`.
- Exact values: `ArcSech[1] = 0`, `ArcSech[0] = Infinity`, `I Pi/2` at every infinity, and an exact rational whose `ArcCosh[1/z]` has a closed form (`ArcSech[2] = I Pi/3`, `ArcSech[-2] = 2 I Pi/3`, `ArcSech[-1] = I Pi`).
- `ArcSech[1/2]` stays symbolic, because `ArcCosh[2]` has no closed form.
- A machine real takes `1/x` as a real number, so a negative argument lands on the same side of the cut as `ArcCosh[1/x]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
