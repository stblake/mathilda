# InverseJacobiSN

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseJacobiSN[v, m]`**

gives the inverse of JacobiSN: EllipticF\[ArcSin\[v\], m\].

<details>
<summary>Notes</summary>

Real on the principal interval through a machine Carlson kernel; complex beyond it with EllipticF's branches; compiles.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= InverseJacobiSN[0.5, 0.3]
Out[1]= 0.530637
```

The integral it stands for

```mathematica
In[2]:= NIntegrate[1/Sqrt[(1 - t^2) (1 - 0.3 t^2)], {t, 0, 0.5}]
Out[2]= 0.530637
```

```mathematica
In[3]:= JacobiSN[InverseJacobiSN[0.5, 0.3], 0.3]
Out[3]= 0.5
```

Between ArcSin and ArcTanh

```mathematica
In[4]:= {InverseJacobiSN[v, 0], InverseJacobiSN[v, 1]}
Out[4]= {ArcSin[v], ArcTanh[v]}
```

```mathematica
In[5]:= {InverseJacobiSN[0, m], InverseJacobiSN[1, m]}
Out[5]= {0, EllipticK[m]}

In[6]:= N[InverseJacobiSN[1/2, 3/10], 30]
Out[6]= 0.530636899539867425012708860395

In[7]:= InverseJacobiSN[{-0.5, 0., 0.5, 0.9}, 0.3]
Out[7]= {-0.530637, 0.0, 0.530637, 1.18206}
```

Complex outside -1 to 1

```mathematica
In[8]:= InverseJacobiSN[2., 0.3]
Out[8]= 1.21719 - 2.07536*I
```

```mathematica
In[9]:= Chop[JacobiSN[InverseJacobiSN[2., 0.3], 0.3]]
Out[9]= 2.0

In[10]:= D[InverseJacobiSN[v, m], v]
Out[10]= JacobiCD[InverseJacobiSN[v, m], m]/(1 - v^2)
```

Solve returns one solution of a periodic equation

```mathematica
In[11]:= Solve[JacobiSN[u, 1/3] == 1/2, u]
Out[11]= {{u -> InverseJacobiSN[1/2, 1/3]}}
```

## Implementation notes

**Algorithm.** `builtin_inv_jacobi_sn` calls `jac_builtin`. Real machine arguments with `|v| <= 1` and `0 <= m <= 1` go to `jac_inverse`, which computes `EllipticF` at `asin(v)` with the machine Carlson kernel `elliptic_machine_f`.

The exact rules are: `v = 0` gives 0, `v = 1` gives `EllipticK[m]`, `m = 0` gives `ArcSin[v]`, `m = 1` gives `ArcTanh[v]`. Other exact calls stay symbolic.

All other inexact calls evaluate the expression `EllipticF[ArcSin[v], m]`. Complex results therefore have the branches of `ArcSin` and `EllipticF`, and arbitrary precision comes from `EllipticF`. An inexact `m = 1` uses `ArcTanh`, with `ComplexInfinity` at `v = 1`.

**Data structures.** Doubles on the machine path, ordinary expressions otherwise. Packed lists and `Compile[]` share the machine helper.

**Complexity / limits.** One incomplete elliptic integral. `D` in `v` gives `cd(u | m)/(1 - v^2)` at the inverse `u`, which equals `1/(cn dn)`. The parameter derivative is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)
- Tests: [`tests/test_solve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_solve.c)

## Notes & additional examples

### Notes

`InverseJacobiSN[v, m]` is a `u` with `JacobiSN[u, m] == v`, namely `EllipticF[ArcSin[v], m]`. For `-1 <= v <= 1` and `0 <= m < 1` it is the real solution between `-EllipticK[m]` and `EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- All other solutions are `u + 4 j K` and `2 K - u + 4 j K` for integers `j`, apart from the imaginary period.
- `JacobiSN[InverseJacobiSN[v, m], m]` is not simplified for symbolic `v`.
- See also: `JacobiSN`, `EllipticF`, `ArcSin`.
