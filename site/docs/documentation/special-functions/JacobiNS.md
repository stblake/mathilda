# JacobiNS

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiNS[u, m]`**

gives 1/sn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiNS[0.8, 0.4]
Out[1]= 1.43624
```

The reciprocal of sn

```mathematica
In[2]:= 1/JacobiSN[0.8, 0.4]
Out[2]= 1.43624
```

```mathematica
In[3]:= {JacobiNS[u, 0], JacobiNS[u, 1]}
Out[3]= {Csc[u], Coth[u]}
```

A pole at the origin

```mathematica
In[4]:= {JacobiNS[0, m], JacobiNS[0., 0.4]}
Out[4]= {ComplexInfinity, ComplexInfinity}
```

The simple pole has residue 1

```mathematica
In[5]:= Normal[Series[JacobiNS[u, m], {u, 0, 1}]]
Out[5]= 1/u + 1/6 (1 + m) u
```

It inverts this integral: the value is the argument 0.8

```mathematica
In[6]:= NIntegrate[1/Sqrt[(t^2 - 1) (t^2 - 0.4)], {t, JacobiNS[0.8, 0.4], Infinity}]
Out[6]= 0.8
```

```mathematica
In[7]:= N[JacobiNS[1/2, 3/10], 30]
Out[7]= 2.10874537258275213482338541654

In[8]:= JacobiNS[{0.5, 1., 1.5}, 0.4]
Out[8]= {2.11648, 1.23313, 1.0238}

In[9]:= JacobiNS[0.5 + 0.2 I, 0.3]
Out[9]= 1.83263 - 0.645841*I

In[10]:= D[JacobiNS[u, m], u]
Out[10]= -JacobiCS[u, m] JacobiDS[u, m]
```

Odd in u

```mathematica
In[11]:= JacobiNS[-u, m]
Out[11]= -JacobiNS[u, m]
```

## Implementation notes

**Algorithm.** `builtin_jacobi_ns` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Csc[u]`, `m = 1` gives `Coth[u]`, and `u = 0` gives `ComplexInfinity`, also for a machine zero. An argument with a visible minus sign is folded by oddness. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The value is the reciprocal of `sn` at the reduced argument, so it stays accurate near every pole `2 j K`, not only near the origin.

**Calculus.** `D` gives `-cs ds` for the derivative in `u`, and `Series` gives the Laurent series at 0. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)

## Notes & additional examples

### Notes

`JacobiNS[u, m]` is `ns(u | m) = 1/sn(u | m)`, the cosecant of the amplitude. Its square is a Weierstrass elliptic function up to a constant: `ns(u | m)^2 - (1 + m)/3` has a double pole `1/u^2` at the origin and no constant term.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the multiples of `2 EllipticK[m]`.
- See also: `JacobiSN`, `JacobiCS`, `JacobiDS`.
