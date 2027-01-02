# JacobiCN

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiCN[u, m]`**

gives the Jacobi elliptic function cn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (15)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= JacobiSN[0.7, 0.3]
Out[1]= 0.632305

In[2]:= D[JacobiCD[u, m], u]
Out[2]= (-1 + m) JacobiND[u, m] JacobiSD[u, m]

In[3]:= JacobiAmplitude[10., 1.7]
Out[3]= 11.7593
```

### Applications (12)

```mathematica
In[4]:= JacobiCN[0.5, 0.3]
Out[4]= 0.880409
```

Between the cosine and the hyperbolic secant

```mathematica
In[5]:= {JacobiCN[u, 0], JacobiCN[u, 1]}
Out[5]= {Cos[u], Sech[u]}
```

```mathematica
In[6]:= N[JacobiCN[1/2, 3/10], 30]
Out[6]= 0.880408736426462430094627550644
```

The circular identity holds for every m

```mathematica
In[7]:= JacobiCN[0.8, 0.4]^2 + JacobiSN[0.8, 0.4]^2
Out[7]= 1.0
```

```mathematica
In[8]:= JacobiCN[{0., 1., 2., 3.}, 0.9]
Out[8]= {1.0, 0.63794, 0.190867, -0.136569}

In[9]:= JacobiCN[0.5 + 0.2 I, 0.3]
Out[9]= 0.895688 - 0.0926961*I

In[10]:= D[JacobiCN[u, m], u]
Out[10]= -JacobiDN[u, m] JacobiSN[u, m]

In[11]:= Series[JacobiCN[u, m], {u, 0, 5}]
Out[11]= 1 - 1/2 u^2 + 1/24 (1 + 4 m) u^4 + O[u]^6

In[12]:= Integrate[JacobiCN[u, m], u]
Out[12]= ArcSin[Sqrt[m] JacobiSN[u, m]]/Sqrt[m]
```

Even in u

```mathematica
In[13]:= JacobiCN[-u, m]
Out[13]= JacobiCN[u, m]
```

The Duffing oscillator

```mathematica
In[14]:= NDSolveValue[{x''[t] + x[t] + x[t]^3 == 0, x[0] == 1, x'[0] == 0}, x[2], {t, 0, 2}]
Out[14]= -0.859349
```

Its closed form: frequency Sqrt[2], parameter 1/4

```mathematica
In[15]:= JacobiCN[Sqrt[2.] 2, 1/4]
Out[15]= -0.859349
```

## Implementation notes

**Algorithm.** `builtin_jacobi_cn` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Cos[u]`, `m = 1` gives `Sech[u]`, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

Near an odd multiple of `K`, where `cn` is zero, the kernel uses `cn = -k' sn(r)/dn(r)` with the small remainder `r` (and its mirror image), so the relative accuracy is kept.

**Calculus.** `D` gives `-sn dn` for the derivative in `u`. `Integrate` gives an `ArcSin` form and `Series` the Taylor series. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [JacobiSN](../../special-functions/JacobiSN/), [EllipticK](../../special-functions/EllipticK/), [EllipticF](../../special-functions/EllipticF/), [JacobiCD](../../special-functions/JacobiCD/), [JacobiCS](../../special-functions/JacobiCS/), [JacobiDC](../../special-functions/JacobiDC/), [JacobiDS](../../special-functions/JacobiDS/), [JacobiNC](../../special-functions/JacobiNC/)

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)

## Notes & additional examples

### Notes

`JacobiCN[u, m]` is the Jacobi elliptic function `cn(u | m)`, the cosine of the amplitude: `cn(u | m) = Cos[phi]` where `u = EllipticF[phi, m]`. It satisfies `y'' = (2 m - 1) y - 2 m y^3`, which makes it the solution of the undamped Duffing equation and the profile of cnoidal water waves.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` the period is `4 EllipticK[m]`, and the first positive zero is at `EllipticK[m]`.
- See also: `JacobiSN`, `JacobiDN`, `InverseJacobiCN`.
