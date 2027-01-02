# JacobiCD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiCD[u, m]`**

gives cn(u | m)/dn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiCD[0.8, 0.4]
Out[1]= 0.799476
```

The quotient that defines it

```mathematica
In[2]:= JacobiCN[0.8, 0.4]/JacobiDN[0.8, 0.4]
Out[2]= 0.799476
```

```mathematica
In[3]:= {JacobiCD[u, 0], JacobiCD[u, 1], JacobiCD[0, m]}
Out[3]= {Cos[u], 1, 1}
```

The function sn moved by a quarter period

```mathematica
In[4]:= JacobiSN[0.8 + EllipticK[0.4], 0.4]
Out[4]= 0.799476
```

```mathematica
In[5]:= N[JacobiCD[1/2, 3/10], 30]
Out[5]= 0.911699196697401934259104772158

In[6]:= JacobiCD[{0., 1., 2.}, 0.4]
Out[6]= {1.0, 0.681595, -0.219941}

In[7]:= JacobiCD[0.5 + 0.2 I, 0.3]
Out[7]= 0.926328 - 0.0710937*I

In[8]:= D[JacobiCD[u, m], u]
Out[8]= (-1 + m) JacobiND[u, m] JacobiSD[u, m]
```

Even in u

```mathematica
In[9]:= JacobiCD[-u, m]
Out[9]= JacobiCD[u, m]
```

A pendulum released from rest at 2 radians

```mathematica
In[10]:= NDSolveValue[{y''[t] == -Sin[y[t]], y[0] == 2, y'[0] == 0}, y[3], {t, 0, 3}]
Out[10]= -1.35084
```

Its exact solution

```mathematica
In[11]:= 2 ArcSin[Sin[1.] JacobiCD[3., Sin[1.]^2]]
Out[11]= -1.35084
```

## Implementation notes

**Algorithm.** `builtin_jacobi_cd` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Cos[u]`, `m = 1` gives 1, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The kernel computes `sn`, `cn` and `dn` together and divides, with the numerator and denominator picked from the tables `JAC_P` and `JAC_Q`. `dn` has no real zero for `0 <= m < 1`, so the quotient is safe on the real line.

**Calculus.** `D` gives `-(1 - m) sd nd` for the derivative in `u`. The parameter derivative is left inert.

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

`JacobiCD[u, m]` is the quotient `cd(u | m) = cn(u | m)/dn(u | m)`. It equals `sn(u + K | m)` with `K = EllipticK[m]`, so it is to `sn` what the cosine is to the sine. It satisfies the same equation as `sn`, `y'' = -(1 + m) y + 2 m y^3`, with `y(0) = 1` and `y'(0) = 0`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it has no poles and lies between -1 and 1.
- See also: `JacobiDC` (the reciprocal), `JacobiCN`, `JacobiDN`, `JacobiSN`.
