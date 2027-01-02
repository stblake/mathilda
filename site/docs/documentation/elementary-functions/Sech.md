# Sech

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Sech[z]`**

gives the hyperbolic secant of z, 1 / Cosh\[z\].

<details>
<summary>Notes</summary>

Sech is Listable.

</details>

## Examples (16)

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

### Applications (7)

Special values and folds

```mathematica
In[10]:= {Sech[0], Sech[Infinity], Sech[I Pi/3], Sech[Log[2]], Sech[2 + I Pi]}
Out[10]= {1, 0, 2, 4/5, -Sech[2]}
```

30 digits

```mathematica
In[11]:= N[Sech[1], 30]
Out[11]= 0.648054273663885399574977353226
```

A packed machine-real list

```mathematica
In[12]:= Sech[Range[0., 2., 0.5]]
Out[12]= {1.0, 0.886819, 0.648054, 0.425096, 0.265802}
```

A complex argument

```mathematica
In[13]:= Sech[1. + 1. I]
Out[13]= 0.498337 - 0.591084*I
```

Below the double range the value is promoted, not 0.

```mathematica
In[14]:= Sech[800.]
Out[14]= 7.33575*^-348
```

The derivative

```mathematica
In[15]:= D[Sech[x], x]
Out[15]= -Sech[x] Tanh[x]
```

The hyperbolic Pythagorean identity

```mathematica
In[16]:= Simplify[Sech[x]^2 + Tanh[x]^2]
Out[16]= 1
```

## Implementation notes

**Algorithm.** `builtin_sech` (`src/hyperbolic.c`) runs the same cascade as `Coth`:

1. `interval_apply_function`.
2. `strip_inverse_call` (`Sech[ArcSech[x]] = x`).
3. `hyp_of_log` (`Sech[Log[a]] = 2 a/(a^2 + 1)`, so `Sech[Log[2]] = 4/5`).
4. `try_simp_forward_of_inverse_hyp` (`Sech[ArcSinh[x]] = 1/Sqrt[1 + x^2]`).
5. `even_fold` (`Sech[-x] = Sech[x]`).
6. `hyp_ipi_shift` (`Sech[2 + I Pi] = -Sech[2]`).
7. `hyp_i_fold(arg, "Sec", 0)` (`Sech[I y] = Sec[y]`).
8. The special values `Sech[0] = 1` and `Sech[+-Infinity] = 0`.

MPFR arguments use `mpfr_sech` or `mpfr_complex_sech`. A machine real goes through `mth_sech_machine_z` (`1/cosh(x)`) and then `numeric_machine_real_or_promote`, so a result that underflows a double, such as `Sech[800.]`, is promoted to an extended-exponent number instead of returning `0.`.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(Sech, 1.0 / cosh(x), mth_sech_machine_z(z))` in `src/ndkernels.c`, registered with `REG_U`. It is not on the no-check lane list, because `Sech` underflows. `Compile[]` lowers through the descriptor.

**Complexity / limits.** One `cosh` and one division per element. For `|x|` above about 710 the double result is subnormal or zero, so the scalar promotes and a buffer lane is checked. A magnitude past MPFR's exponent range gives `Underflow[]`.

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

**See also:** [Coth](../../elementary-functions/Coth/), [Csch](../../elementary-functions/Csch/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [Sinh](../../elementary-functions/Sinh/), [Cosh](../../elementary-functions/Cosh/), [Tanh](../../elementary-functions/Tanh/)

- Source: [`src/hyperbolic.c`](https://github.com/stblake/mathilda/blob/main/src/hyperbolic.c)
- Specification: [`docs/spec/builtins/elementary-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/elementary-functions.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)
- Tests: [`tests/test_bronstein_hypertangent.c`](https://github.com/stblake/mathilda/blob/main/tests/test_bronstein_hypertangent.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)

## Notes & additional examples

### Notes

- `Sech[z] = 1/Cosh[z]` is even, with `Sech[0] = 1` and `Sech[+-Infinity] = 0`.
- Automatic rewrites: `Sech[I y] = Sec[y]`, a shift by `I Pi` changes the sign (`Sech[2 + I Pi] = -Sech[2]`), `Sech[Log[a]] = 2 a/(a^2 + 1)`, and `Sech[ArcSech[x]] = x`.
- A machine result below the double range is promoted to an extended-exponent number (`Sech[800.]` is `7.33575*10^-348`), not rounded to `0.`. A magnitude past even that range gives `Underflow[]`.
- Scalar, packed list, `NDArray` and `Compile[]` share one machine helper and agree.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
