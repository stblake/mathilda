# Coth

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Coth[z]`**

gives the hyperbolic cotangent of z, Cosh\[z\] / Sinh\[z\].

<details>
<summary>Notes</summary>

Coth is Listable.

</details>

## Examples (17)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= {Coth[0], Coth[Infinity], Coth[I Pi/4], Coth[Log[2]], Sech[0], Sech[I Pi/3], Sech[Log[2]], Csch[I Pi/2], Csch[Log[2]]}
Out[1]= {ComplexInfinity, 1, -I, 5/3, 1, 2, 4/5, -I, 4/3}

In[2]:= {Coth[x + I Pi/2], Sech[2 + I Pi], Coth[ArcTanh[x]], Csch[ArcSinh[x]]}
Out[2]= {Tanh[x], -Sech[2], 1/x, 1/x}

In[3]:= N[{Coth[1], Sech[1], Csch[1]}, 20]
Out[3]= {1.3130352854993313036, 0.64805427366388539957, 0.85091812823932154513}
```

### Scope (6)

```mathematica
In[4]:= Coth[Range[0.5, 2., 0.5]]
Out[4]= {2.16395, 1.31304, 1.10479, 1.03731}

In[5]:= Sech[Range[0., 2., 0.5]]
Out[5]= {1.0, 0.886819, 0.648054, 0.425096, 0.265802}

In[6]:= {Coth[1. + 1. I], Sech[1. + 1. I], Csch[1. + 1. I]}
Out[6]= {0.868014 - 0.217622*I, 0.498337 - 0.591084*I, 0.303931 - 0.621518*I}

In[7]:= {Sech[800.], Csch[-800.]}
Out[7]= {7.33575*^-348, -7.33575*^-348}

In[8]:= {D[Coth[x], x], D[Sech[x], x], D[Csch[x], x]}
Out[8]= {-Csch[x]^2, -Sech[x] Tanh[x], -Coth[x] Csch[x]}

In[9]:= Series[Coth[x], {x, 0, 5}]
Out[9]= 1/x + 1/3 x - 1/45 x^3 + 2/945 x^5 + O[x]^6
```

### Applications (8)

Special values; Coth of a Log is rational

```mathematica
In[10]:= {Coth[0], Coth[Infinity], Coth[-Infinity], Coth[I Pi/4], Coth[Log[2]]}
Out[10]= {ComplexInfinity, 1, -1, -I, 5/3}
```

30 digits

```mathematica
In[11]:= N[Coth[1], 30]
Out[11]= 1.31303528549933130363616124693
```

A packed machine-real list

```mathematica
In[12]:= Coth[Range[0.5, 2., 0.5]]
Out[12]= {2.16395, 1.31304, 1.10479, 1.03731}
```

A complex argument

```mathematica
In[13]:= Coth[1. + 1. I]
Out[13]= 0.868014 - 0.217622*I
```

A complex argument at 25 digits

```mathematica
In[14]:= N[Coth[2 + I], 25]
Out[14]= 0.9843292264581910294718882 - 0.03279775553375259406276455*I
```

The quarter-period shift and forward-of-inverse folds

```mathematica
In[15]:= {Coth[x + I Pi/2], Coth[ArcTanh[x]], Coth[ArcCoth[x]]}
Out[15]= {Tanh[x], 1/x, x}
```

The Laurent expansion at the pole

```mathematica
In[16]:= Series[Coth[x], {x, 0, 5}]
Out[16]= 1/x + 1/3 x - 1/45 x^3 + 2/945 x^5 + O[x]^6
```

The hyperbolic Pythagorean identity

```mathematica
In[17]:= Simplify[Coth[x]^2 - Csch[x]^2]
Out[17]= 1
```

## Implementation notes

**Algorithm.** `builtin_coth` (`src/hyperbolic.c`) tries, in order:

1. An `Interval` argument, through `interval_apply_function`.
2. `strip_inverse_call` (`Coth[ArcCoth[x]] = x`).
3. `hyp_of_log`, which makes `Coth[Log[a]]` the rational function `(a^2 + 1)/(a^2 - 1)`.
4. `try_simp_forward_of_inverse_hyp` (`Coth[ArcTanh[x]] = 1/x`, `Coth[ArcSinh[x]] = Sqrt[1 + x^2]/x`, taken as reciprocals of the `Tanh` rules so both families agree on every branch).
5. `odd_fold`.
6. `hyp_ipi_shift`, the quarter-period table (`Coth[x + I Pi/2] = Tanh[x]`; a multiple of `I Pi` drops out).
7. `hyp_i_fold(arg, "Cot", -1)` (`Coth[I y] = -I Cot[y]`).
8. The special values `Coth[0] = ComplexInfinity` and `Coth[+-Infinity] = +-1`.

MPFR arguments use `mpfr_coth` or `mpfr_complex_coth`. A machine argument calls `mth_coth_machine_z`, which is `1/tanh(x)` for a real argument and `1/ctanh(z)` otherwise.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(Coth, 1.0 / tanh(x), mth_coth_machine_z(z))` in `src/ndkernels.c`, the same expression as the scalar helper (the `MTH_ELEM_FWD` table in `src/mth_machine_elem.h`). `Compile[]` lowers through that descriptor, so every surface returns the same value.

**Complexity / limits.** One `tanh` and one division per element. `Coth[0.]` hits the pole, and the pole rule in `src/infinity_rules.c` answers `ComplexInfinity` as the exact call does. Exact values appear only through the folds above. `Coth[1]` stays symbolic.

- `Listable`, `NumericFunction`, `Protected`.
- **Special values.** `Coth[0]` and `Csch[0]` are `ComplexInfinity`, and so are `Coth[0.]` and `Csch[0.]`. `Sech[0] = 1`, `Coth[+-Infinity] = +-1`, and `Sech` and `Csch` are `0` at `+-Infinity`.
- **Automatic rewrites**, shared with `Sinh`, `Cosh` and `Tanh` (see Hyperbolic Functions):
  - parity: `Coth` and `Csch` are odd, `Sech` is even;
  - the imaginary-unit bridge: `Coth[I y]` is `-I Cot[y]`, `Sech[I y]` is `Sec[y]`, and `Csch[I y]` is `-I Csc[y]`;
  - the `I Pi/2` quarter-period shifts (`Coth[x + I Pi/2]` is `Tanh[x]`);
  - rational functions of `a` at `Log[a]` (`Coth[Log[2]]` is `5/3`);
  - forward-of-inverse folds (`Coth[ArcTanh[x]]` is `1/x`, `Csch[ArcSinh[x]]` is `1/x`).
- **Range.** A machine `Sech` or `Csch` that underflows a double is promoted to an extended-exponent number (`Sech[800.]` is `7.33575*10^-348`), never `0.`.
- **Buffers and Compile.** Each has a real-closed ND kernel (`1/tanh`, `1/cosh`, `1/sinh`) that is the same expression as the scalar machine helper. `Compile[]` lowers all three at scalar and array shapes, and every surface agrees.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Sech](../../elementary-functions/Sech/), [Csch](../../elementary-functions/Csch/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Sinh](../../elementary-functions/Sinh/), [Cosh](../../elementary-functions/Cosh/), [Tanh](../../elementary-functions/Tanh/)

- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_audit_simplification.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_simplification.c)

## Notes & additional examples

### Notes

- `Coth[z] = Cosh[z]/Sinh[z]` is odd, with poles at `z = k I Pi`. `Coth[0]` and `Coth[0.]` are both `ComplexInfinity`, and `Coth[+-Infinity] = +-1`.
- Automatic rewrites: `Coth[I y] = -I Cot[y]`, the quarter-period shift `Coth[x + I Pi/2] = Tanh[x]`, a multiple of `I Pi` drops out, `Coth[Log[a]] = (a^2 + 1)/(a^2 - 1)`, and forward-of-inverse compositions such as `Coth[ArcTanh[x]] = 1/x`.
- Scalar, packed list, `NDArray` and `Compile[]` evaluate the same `1/tanh(x)` machine expression and agree.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
