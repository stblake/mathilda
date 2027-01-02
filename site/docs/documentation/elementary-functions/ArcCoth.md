# ArcCoth

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArcCoth[z]`**

gives the inverse hyperbolic cotangent of z, ArcTanh\[1/z\]; branch cut along the real axis on \[-1, 1\].

<details>
<summary>Notes</summary>

ArcCoth is Listable.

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

Special values

```mathematica
In[8]:= {ArcCoth[0], ArcCoth[1], ArcCoth[Infinity], ArcCoth[I]}
Out[8]= {(1/2*I) Pi, Infinity, 0, (-1/4*I) Pi}
```

Equals ArcTanh[1/2]

```mathematica
In[9]:= N[ArcCoth[2], 30]
Out[9]= 0.549306144334054845697622618461
```

Real for |x| > 1, complex inside (-1, 1)

```mathematica
In[10]:= ArcCoth[{-3., -0.5, 0.5, 2., 10.}]
Out[10]= {-0.346574, -0.549306 + 1.5708*I, 0.549306 - 1.5708*I, 0.549306, 0.100335}
```

A complex argument

```mathematica
In[11]:= ArcCoth[1. + 1. I]
Out[11]= 0.402359 - 0.553574*I
```

Arbitrary precision on the cut

```mathematica
In[12]:= ArcCoth[N[1/2, 25]]
Out[12]= 0.5493061443340548456976226 - 1.570796326794896619231322*I
```

The same derivative as ArcTanh

```mathematica
In[13]:= D[ArcCoth[x], x]
Out[13]= 1/(1 - x^2)
```

Decays to 0

```mathematica
In[14]:= Limit[ArcCoth[x], x -> Infinity]
Out[14]= 0
```

## Implementation notes

**Algorithm.** `builtin_arccoth` (`src/hyperbolic.c`) treats `ArcCoth[z]` as `ArcTanh[1/z]`. It starts with `odd_fold`, then `hyp_i_fold(arg, "ArcCot", -1)` (`ArcCoth[I y] = -I ArcCot[y]`, so `ArcCoth[I] = -I Pi/4`). Every infinity gives `0` (`is_any_infinity`). `ArcCoth[1]` is `Infinity`, and `ArcCoth[0]` is the principal value `I Pi/2`. For an arbitrary-precision real the result is `mpfr_atanh_recip_op`, which computes `sign(x) log1p(2/(|x| - 1))/2` without ever forming `1/x`, so precision is kept next to `x = +-1`. Off the real domain it is `mpfr_complex_acoth`. A machine argument calls `catanh(1/c)`, and for a real `0 < |x| < 1` (where `1/x` lies on `ArcTanh`'s cut) the imaginary sign is flipped to the lower side.

**Data structures.** `Expr` trees. The buffer kernel is `NDKU_ArcCoth = UK_ESC_RECIP_FLIP(ArcCoth, catanh(1.0 / z))` (`src/ndkernels.c`). It is escaping (complex dtype as soon as one element is complex) and applies the same flip. `Compile[]` lowers through it.

**Complexity / limits.** One reciprocal and one `catanh` per element. The value is real only for real `|x| > 1`. A real `x` inside `(-1, 1)` gives `ArcTanh[x]`'s real part plus `-+ I Pi/2`. Exact closed forms come only from the special points and the `ArcCot` bridge; `ArcCoth[2]` stays symbolic.

- `Listable`, `NumericFunction`, `Protected`.
- **Real domain.** `ArcCoth` is real for `|x| > 1`, `ArcSech` on `(0, 1]`, and `ArcCsch` on the real line except `0`. `ArcCoth` inside `(-1, 1)` has imaginary part `-+ Pi/2`. `ArcSech` is purely imaginary on `(1, Infinity)` and has imaginary part `Pi` on `(-Infinity, 0)`. Machine, `N` and MPFR evaluation agree on the side of each cut.
- **Exact values.** `ArcCoth[0] = I Pi/2`, `ArcCoth[+-1] = +-Infinity`, `ArcSech[0] = Infinity`, `ArcSech[1] = 0` and `ArcCsch[0] = ComplexInfinity`. At every infinity `ArcCoth` and `ArcCsch` give `0`, and `ArcSech` gives `I Pi/2`. An exact rational or algebraic number whose `ArcCosh[1/z]` has a closed form gives an exact `ArcSech` (`ArcSech[-2]` is `2 I Pi/3`, `ArcSech[Sqrt[2]]` is `I Pi/4`, `ArcSech[2/Sqrt[3]]` is `I Pi/6`, `ArcSech[-Sqrt[2]]` is `3 I Pi/4`, as in the reference). `ArcCosh[I]` and `ArcSech[I]` stay unevaluated, as they do in the reference (`ArcSinh[I] = I Pi/2`, `ArcTanh[I] = I Pi/4`, `ArcCoth[I] = -I Pi/4`, `ArcCsch[I] = -I Pi/2` are exact in both). Imaginary arguments go to the circular twins: `ArcCoth[I y]` is `-I ArcCot[y]`, and `ArcCsch[I y]` is `-I ArcCsc[y]`.
- **Arbitrary precision.** A real `ArcCoth` argument is computed as `sign(x) log1p(2/(|x| - 1))/2`, and a real `ArcSech` argument with a `log1p` of an uncancelled sum. Neither forms `1/x`, so accuracy is kept next to `x = +-1`.
- **Buffers and Compile.** `ArcCsch` has a real-closed ND kernel. `ArcCoth` and `ArcSech` have escaping kernels that apply the same cut sides. `Compile[]` lowers all three at scalar and array shapes.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [ArcSech](../../elementary-functions/ArcSech/), [ArcCsch](../../elementary-functions/ArcCsch/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Pi](../../mathematical-constants/Pi/), [N](../../arithmetic/N/)

- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_simplification.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_simplification.c)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

## Notes & additional examples

### Notes

- `ArcCoth[z]` is `ArcTanh[1/z]`. It is real for real `|x| > 1`. Inside `(-1, 1)` it is complex, with imaginary part `-Pi/2` for `0 < x < 1` and `+Pi/2` for `-1 < x < 0`. Exact, machine and MPFR evaluation agree on the side.
- Exact values: `ArcCoth[0] = I Pi/2`, `ArcCoth[+-1] = +-Infinity`, `0` at every infinity, and `ArcCoth[I y] = -I ArcCot[y]` (`ArcCoth[I] = -I Pi/4`). `ArcCoth[2]` stays symbolic.
- Its derivative, `1/(1 - x^2)`, is the same as `ArcTanh`'s. On the real line, away from `0` and `+-1`, the two differ by the constant `+-I Pi/2` (`ArcCoth[0.5] - ArcTanh[0.5]` is `-1.5708 I`).
- At arbitrary precision, a real argument is evaluated without forming `1/x`, so accuracy is kept next to `x = +-1`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
