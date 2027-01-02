# JacobiSN

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiSN[u, m]`**

gives the Jacobi elliptic function sn(u | m) (parameter m = k^2).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (16)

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

### Applications (13)

```mathematica
In[4]:= JacobiSN[0.5, 0.3]
Out[4]= 0.474216
```

Between the sine and the hyperbolic tangent

```mathematica
In[5]:= {JacobiSN[u, 0], JacobiSN[u, 1]}
Out[5]= {Sin[u], Tanh[u]}
```

```mathematica
In[6]:= N[JacobiSN[1/2, 3/10], 30]
Out[6]= 0.474215622711820625396059167018
```

The inverse of the elliptic integral of the first kind

```mathematica
In[7]:= JacobiSN[EllipticF[0.7, 0.3], 0.3] - Sin[0.7] // Chop
Out[7]= 0
```

```mathematica
In[8]:= JacobiSN[{0.5, 1., 1.5}, 0.3]
Out[8]= {0.474216, 0.818771, 0.983958}
```

Complex argument

```mathematica
In[9]:= JacobiSN[0.5 + 0.2 I, 0.3]
Out[9]= 0.485382 + 0.171055*I
```

A parameter outside 0 to 1

```mathematica
In[10]:= {JacobiSN[0.5, 2.], JacobiSN[0.5, -1.]}
Out[10]= {0.444985, 0.496891}
```

```mathematica
In[11]:= D[JacobiSN[u, m], u]
Out[11]= JacobiCN[u, m] JacobiDN[u, m]

In[12]:= Series[JacobiSN[u, m], {u, 0, 5}]
Out[12]= u + 1/6 (-1 - m) u^3 + 1/120 (1 + 14 m + m^2) u^5 + O[u]^6

In[13]:= Integrate[JacobiSN[u, m], u]
Out[13]= Log[-Sqrt[m] JacobiCN[u, m] + JacobiDN[u, m]]/Sqrt[m]
```

Odd in u

```mathematica
In[14]:= JacobiSN[-u, m]
Out[14]= -JacobiSN[u, m]
```

The real period is 4 K

```mathematica
In[15]:= JacobiSN[1. + 4 EllipticK[0.3], 0.3] - JacobiSN[1., 0.3] // Chop
Out[15]= 0
```

An anharmonic oscillator

```mathematica
In[16]:= NDSolveValue[{y''[t] == -1.3 y[t] + 0.6 y[t]^3, y[0] == 0, y'[0] == 1}, y[2], {t, 0, 2}] - JacobiSN[2., 0.3] // Chop[#, 10^-5] &
Out[16]= 0
```

## Implementation notes

**Algorithm.** `builtin_jacobi_sn` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Sin[u]`, `m = 1` gives `Tanh[u]`, and `u = 0` gives 0. An argument with a visible minus sign is folded by oddness. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

For `sn` itself the quarter-period reduction matters near the zeros: the value comes from a small argument and not from the sine of an angle near a multiple of `Pi`, so its relative accuracy is kept.

**Calculus.** `D` gives `cn dn` for the derivative in `u`. `Integrate` and `Series` know the function. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision; the mean iteration converges quadratically. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [JacobiCN](../../special-functions/JacobiCN/), [EllipticK](../../special-functions/EllipticK/), [EllipticF](../../special-functions/EllipticF/), [JacobiCD](../../special-functions/JacobiCD/), [JacobiCS](../../special-functions/JacobiCS/), [JacobiDC](../../special-functions/JacobiDC/), [JacobiDS](../../special-functions/JacobiDS/), [JacobiNC](../../special-functions/JacobiNC/)

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)
- Tests: [`tests/test_numeric_tower_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_review.c)
- Tests: [`tests/test_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_solve.c)

## Notes & additional examples

### Notes

`JacobiSN[u, m]` is the Jacobi elliptic function `sn(u | m)`, the sine of the amplitude: `sn(u | m) = Sin[phi]` where `u = EllipticF[phi, m]`. It satisfies `y'' = -(1 + m) y + 2 m y^3`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it is periodic with period `4 EllipticK[m]` and has the same zeros and sign changes as a sine.
- `JacobiSN[EllipticK[m], m]` is 1, but the exact call is not simplified.
- See also: `JacobiCN`, `JacobiDN`, `JacobiAmplitude`, `InverseJacobiSN`, `EllipticF`.
