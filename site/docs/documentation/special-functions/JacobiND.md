# JacobiND

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiND[u, m]`**

gives 1/dn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiND[0.8, 0.4]
Out[1]= 1.1138
```

The reciprocal of dn

```mathematica
In[2]:= 1/JacobiDN[0.8, 0.4]
Out[2]= 1.1138
```

```mathematica
In[3]:= {JacobiND[u, 0], JacobiND[u, 1], JacobiND[0, m]}
Out[3]= {1, Cosh[u], 1}
```

The largest value on the real line

```mathematica
In[4]:= {JacobiND[EllipticK[0.4], 0.4], 1/Sqrt[0.6]}
Out[4]= {1.29099, 1.29099}
```

The function dn moved by a quarter period and scaled

```mathematica
In[5]:= JacobiDN[0.8 + EllipticK[0.4], 0.4]/Sqrt[0.6]
Out[5]= 1.1138
```

```mathematica
In[6]:= N[JacobiND[1/2, 3/10], 30]
Out[6]= 1.03554083345191008413958674857

In[7]:= JacobiND[{0., 1., 2.}, 0.4]
Out[7]= {1.0, 1.16488, 1.27844}

In[8]:= JacobiND[0.5 + 0.2 I, 0.3]
Out[8]= 1.03138 + 0.0273654*I

In[9]:= D[JacobiND[u, m], u]
Out[9]= m JacobiCD[u, m] JacobiSD[u, m]
```

Even in u

```mathematica
In[10]:= JacobiND[-u, m]
Out[10]= JacobiND[u, m]
```

A solution of this equation

```mathematica
In[11]:= NDSolveValue[{y''[t] == 1.6 y[t] - 1.2 y[t]^3, y[0] == 1, y'[0] == 0}, y[2], {t, 0, 2}] - JacobiND[2., 0.4] // Chop[#, 10^-5] &
Out[11]= 0
```

## Implementation notes

**Algorithm.** `builtin_jacobi_nd` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives 1, `m = 1` gives `Cosh[u]`, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The value is the reciprocal of `dn`. The transformation for negative parameters is itself written with this function: `dn(u | m) = nd(u sqrt(1 - m) | -m/(1 - m))` for `m < 0`.

**Calculus.** `D` gives `m sd cd` for the derivative in `u`. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)

## Notes & additional examples

### Notes

`JacobiND[u, m]` is `nd(u | m) = 1/dn(u | m)`. It satisfies `y'' = (2 - m) y - 2 (1 - m) y^3` with `y(0) = 1` and `y'(0) = 0`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it has no poles. It oscillates between 1 and `1/Sqrt[1 - m]` with period `2 EllipticK[m]`.
- See also: `JacobiDN`, `JacobiSD`, `JacobiCD`.
