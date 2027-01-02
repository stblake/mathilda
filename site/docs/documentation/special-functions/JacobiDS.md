# JacobiDS

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiDS[u, m]`**

gives dn(u | m)/sn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiDS[0.8, 0.4]
Out[1]= 1.28949
```

The quotient that defines it

```mathematica
In[2]:= JacobiDN[0.8, 0.4]/JacobiSN[0.8, 0.4]
Out[2]= 1.28949
```

```mathematica
In[3]:= {JacobiDS[u, 0], JacobiDS[u, 1]}
Out[3]= {Csc[u], Csch[u]}
```

A pole at the origin

```mathematica
In[4]:= JacobiDS[0, m]
Out[4]= ComplexInfinity
```

It inverts this integral: the value is the argument 0.8

```mathematica
In[5]:= NIntegrate[1/Sqrt[(t^2 + 0.4) (t^2 - 0.6)], {t, JacobiDS[0.8, 0.4], Infinity}]
Out[5]= 0.8
```

Always 1 - m

```mathematica
In[6]:= JacobiDS[0.8, 0.4]^2 - JacobiCS[0.8, 0.4]^2
Out[6]= 0.6
```

```mathematica
In[7]:= N[JacobiDS[1/2, 3/10], 30]
Out[7]= 2.03637104830852722448160613198

In[8]:= JacobiDS[{0.5, 1., 1.5}, 0.4]
Out[8]= {2.01978, 1.05858, 0.805093}

In[9]:= JacobiDS[0.5 + 0.2 I, 0.3]
Out[9]= 1.75903 - 0.672866*I

In[10]:= D[JacobiDS[u, m], u]
Out[10]= -JacobiCS[u, m] JacobiNS[u, m]
```

Odd in u

```mathematica
In[11]:= JacobiDS[-u, m]
Out[11]= -JacobiDS[u, m]
```

## Implementation notes

**Algorithm.** `builtin_jacobi_ds` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` and `m = 1` give `Csc[u]` and `Csch[u]`, and `u = 0` gives `ComplexInfinity`, also for a machine zero. An argument with a visible minus sign is folded by oddness. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The quotient is formed from `dn` and `sn` of the reduced argument, so it stays accurate near its poles at multiples of `2K`.

**Calculus.** `D` gives `-cs ns` for the derivative in `u`. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

## Notes & additional examples

### Notes

`JacobiDS[u, m]` is the quotient `ds(u | m) = dn(u | m)/sn(u | m)`. For `0 <= m < 1` it is positive on `0 < u < 2 K`, with the smallest value `Sqrt[1 - m]` at `K = EllipticK[m]`. Its square differs from `cs^2` and `ns^2` by constants: `ds^2 = cs^2 + 1 - m = ns^2 - m`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the multiples of `2 EllipticK[m]`. `JacobiDS[0, m]` gives `ComplexInfinity`.
- See also: `JacobiSD` (the reciprocal), `JacobiCS`, `JacobiNS`.
