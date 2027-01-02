# Hypergeometric0F1

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Hypergeometric0F1[b, z]`**

is the confluent hypergeometric 0F1, equal to HypergeometricPFQ\[{}, {b}, z\].

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Hypergeometric0F1[1/2, z]
Out[1]= Cosh[2 Sqrt[z]]
```

### Applications (13)

```mathematica
In[2]:= Hypergeometric0F1[1/2, z]
Out[2]= Cosh[2 Sqrt[z]]

In[3]:= Hypergeometric0F1[3/2, z]
Out[3]= Sinh[2 Sqrt[z]]/(2 Sqrt[z])

In[4]:= Hypergeometric0F1[2, 1.5]
Out[4]= 1.96279
```

The defining series

```mathematica
In[5]:= Sum[1.5^k/(Pochhammer[2, k] k!), {k, 0, 20}]
Out[5]= 1.96279
```

```mathematica
In[6]:= Hypergeometric0F1[b, 0]
Out[6]= 1
```

A modified Bessel function

```mathematica
In[7]:= {Hypergeometric0F1[1, 1.], BesselI[0, 2.]}
Out[7]= {2.27959, 2.27959}
```

A negative argument gives the oscillating one

```mathematica
In[8]:= {Hypergeometric0F1[1, -2.5^2/4], BesselJ[0, 2.5]}
Out[8]= {-0.0483838, -0.0483838}
```

The value at -Pi^2/16 is 2/Pi

```mathematica
In[9]:= N[Hypergeometric0F1[3/2, -(Pi^2/16)] Pi/2, 40]
Out[9]= 1.000000000000000000000000000000000000000
```

No cancellation far out on the negative axis

```mathematica
In[10]:= {Hypergeometric0F1[0.5, -10000.], Cos[200.]}
Out[10]= {0.487188, 0.487188}
```

```mathematica
In[11]:= Hypergeometric0F1[2.5, 1. + I]
Out[11]= 1.39074 + 0.522727*I

In[12]:= Hypergeometric0F1[2, {0., 1., 2.}]
Out[12]= {1.0, 1.59064, 2.39483}

In[13]:= D[Hypergeometric0F1[b, z], z]
Out[13]= Hypergeometric0F1[1 + b, z]/b

In[14]:= Series[Hypergeometric0F1[b, z], {z, 0, 2}]
Out[14]= 1 + z/b + z^2/(2 b (1 + b)) + O[z]^3
```

## Implementation notes

**Algorithm.** `builtin_hypergeometric_0f1` tries three steps in order:

1. Machine arguments go to `hg_machine_head`, which calls the kernel `sf_machine_hyper0f1` (or `sf_machine_hyper0f1_c` for complex numbers). It sums the series for small arguments and uses Bessel-type asymptotic and elementary forms for large ones.
2. `hg_0f1_halfint_exact` writes the values at `b = 1/2` and `b = 3/2` for an exact rational `z` directly.
3. Everything else is passed on as `HypergeometricPFQ[{}, {b}, z]` and evaluated there. That supplies `z = 0`, the elementary forms at symbolic `z`, and arbitrary precision through Arb (`flint_num_hyp0f1`). Arb uses Bessel asymptotics for large `|z|`, so a large negative `z` does not lose digits. If the call does not reduce, it keeps its own head.

**Data structures.** Doubles in (re, im) pairs on the machine path, Arb balls for arbitrary precision. Packed lists, `NDArray`s and `Compile[]` use the machine kernel.

**Complexity / limits.** The function is entire in `z`. A value too large for a double is returned as an extended-exponent number, and one beyond that range as `Overflow[]`. `D` in `z` raises `b` by 1 and divides by `b`; the derivative in `b` is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [HypergeometricPFQ](../../special-functions/HypergeometricPFQ/), [Hypergeometric1F1](../../special-functions/Hypergeometric1F1/), [Hypergeometric2F1](../../special-functions/Hypergeometric2F1/), [D](../../calculus/D/), [FunctionExpand](../../special-functions/FunctionExpand/), [Simplify](../../simplification/Simplify/), [Integrate](../../calculus/Integrate/), [Listable](../../expression-information/Listable/)

- NIST DLMF, §16.2 (generalized hypergeometric series) and §10.39 (relations to modified Bessel functions).
- Source: [`src/special_functions/hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hypergeopfq.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hypergeopfq.c)

## Notes & additional examples

### Notes

`Hypergeometric0F1[b, z]` is the confluent hypergeometric limit function, the series `Sum[z^k/(Pochhammer[b, k] k!), {k, 0, Infinity}]`. It equals `HypergeometricPFQ[{}, {b}, z]` and converges for all `z`.

- It is the engine of the Bessel functions: `BesselJ[n, x] = (x/2)^n/Gamma[n + 1] Hypergeometric0F1[n + 1, -x^2/4]`.
- It has poles at `b = 0, -1, -2, ...`, where the value is `ComplexInfinity`. `Hypergeometric0F1Regularized` is finite there.
- `b = 1/2` and `b = 3/2` have elementary forms. Other exact calls stay symbolic.
- See also: `Hypergeometric0F1Regularized`, `Hypergeometric1F1`, `HypergeometricPFQ`, `BesselJ`.
