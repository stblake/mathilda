# JacobiDN

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiDN[u, m]`**

gives the Jacobi elliptic function dn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= JacobiDN[0.5, 0.3]
Out[1]= 0.965679
```

Constant at m = 0

```mathematica
In[2]:= {JacobiDN[u, 0], JacobiDN[u, 1]}
Out[2]= {1, Sech[u]}
```

```mathematica
In[3]:= N[JacobiDN[1/2, 3/10], 30]
Out[3]= 0.965678964745951198806882942329
```

The identity that defines it

```mathematica
In[4]:= JacobiDN[0.8, 0.4]^2 + 0.4 JacobiSN[0.8, 0.4]^2
Out[4]= 1.0
```

Largest value 1, smallest value Sqrt[1 - m]

```mathematica
In[5]:= {JacobiDN[0., 0.3], JacobiDN[EllipticK[0.3], 0.3], Sqrt[0.7]}
Out[5]= {1.0, 0.83666, 0.83666}
```

```mathematica
In[6]:= JacobiDN[{0.5, 1., 1.5}, 0.9]
Out[6]= {0.897979, 0.682841, 0.487466}

In[7]:= JacobiDN[0.5 + 0.2 I, 0.3]
Out[7]= 0.968896 - 0.0257076*I

In[8]:= D[JacobiDN[u, m], u]
Out[8]= -m JacobiCN[u, m] JacobiSN[u, m]
```

The amplitude

```mathematica
In[9]:= Integrate[JacobiDN[u, m], u]
Out[9]= JacobiAmplitude[u, m]
```

```mathematica
In[10]:= Series[JacobiDN[u, m], {u, 0, 5}]
Out[10]= 1 - 1/2 m u^2 + 1/24 (4 m + m^2) u^4 + O[u]^6
```

Its square integrates to the second kind

```mathematica
In[11]:= NIntegrate[JacobiDN[t, 0.3]^2, {t, 0, 1}] - EllipticE[JacobiAmplitude[1., 0.3], 0.3] // Chop
Out[11]= 0
```

The real period is 2 K

```mathematica
In[12]:= JacobiDN[1. + 2 EllipticK[0.3], 0.3] - JacobiDN[1., 0.3] // Chop
Out[12]= 0
```

## Implementation notes

**Algorithm.** `builtin_jacobi_dn` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives 1, `m = 1` gives `Sech[u]`, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

`dn` is taken as `sqrt(1 - m sn^2)` while `m sn^2 <= 1/2`. Above that the subtraction would cancel, and `jac_agm_phi` uses `cos(phi_0)/cos(phi_1 - phi_0)` from the last two angles of the mean iteration.

**Calculus.** `D` gives `-m sn cn` for the derivative in `u`, and `Integrate` gives `JacobiAmplitude[u, m]`. The parameter derivative is left inert.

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

`JacobiDN[u, m]` is the Jacobi elliptic function `dn(u | m) = Sqrt[1 - m sn(u | m)^2]`, the derivative of the amplitude with respect to `u`. It satisfies `y'' = (2 - m) y - 2 y^3`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it is positive, even, and periodic with period `2 EllipticK[m]`, half that of `sn` and `cn`.
- See also: `JacobiSN`, `JacobiCN`, `JacobiAmplitude`, `InverseJacobiDN`, `EllipticE`.
