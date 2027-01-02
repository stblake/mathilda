# InverseJacobiCN

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseJacobiCN[v, m]`**

gives the inverse of JacobiCN: EllipticF\[ArcCos\[v\], m\].

<details>
<summary>Notes</summary>

Real on the principal interval through a machine Carlson kernel; complex beyond it with EllipticF's branches; compiles.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= InverseJacobiCN[0.5, 0.3]
Out[1]= 1.09914
```

The integral it stands for

```mathematica
In[2]:= NIntegrate[1/Sqrt[(1 - t^2) (0.7 + 0.3 t^2)], {t, 0.5, 1}]
Out[2]= 1.09914
```

```mathematica
In[3]:= JacobiCN[InverseJacobiCN[0.5, 0.3], 0.3]
Out[3]= 0.5
```

Between ArcCos and ArcSech

```mathematica
In[4]:= {InverseJacobiCN[v, 0], InverseJacobiCN[v, 1]}
Out[4]= {ArcCos[v], ArcSech[v]}
```

```mathematica
In[5]:= {InverseJacobiCN[1, m], InverseJacobiCN[0, m]}
Out[5]= {0, EllipticK[m]}

In[6]:= N[InverseJacobiCN[1/2, 3/10], 30]
Out[6]= 1.09913522309204300963528736079

In[7]:= InverseJacobiCN[{-0.5, 0., 0.5, 1.}, 0.3]
Out[7]= {2.32864, 1.71389, 1.09914, 0.0}
```

A complex inverse, checked

```mathematica
In[8]:= Chop[JacobiCN[InverseJacobiCN[2., 0.3], 0.3]]
Out[8]= 2.0
```

```mathematica
In[9]:= D[InverseJacobiCN[v, m], v]
Out[9]= -JacobiDS[InverseJacobiCN[v, m], m]/(1 - m + m v^2)
```

When the oscillator x'' + x + x^3 == 0 started at 1 first reaches 1/2

```mathematica
In[10]:= t0 = InverseJacobiCN[0.5, 1/4]/Sqrt[2.]
Out[10]= 0.770429
```

```mathematica
In[11]:= NDSolveValue[{x''[t] + x[t] + x[t]^3 == 0, x[0] == 1, x'[0] == 0}, x[t0], {t, 0, t0}]
Out[11]= 0.5
```

## Implementation notes

**Algorithm.** `builtin_inv_jacobi_cn` calls `jac_builtin`. Real machine arguments with `|v| <= 1` and `0 <= m <= 1` go to `jac_inverse`, which computes `EllipticF` at `acos(v)` with the machine Carlson kernel `elliptic_machine_f`. For negative `v` the angle is above `Pi/2` and that kernel adds `2K`.

The exact rules are: `v = 1` gives 0, `v = 0` gives `EllipticK[m]`, `m = 0` gives `ArcCos[v]`, `m = 1` gives `ArcSech[v]`. Other exact calls stay symbolic.

All other inexact calls evaluate the expression `EllipticF[ArcCos[v], m]`. Complex results have the branches of those two functions. An inexact `m = 1` uses `ArcSech`, with `ComplexInfinity` at `v = 0`.

**Data structures.** Doubles on the machine path, ordinary expressions otherwise. Packed lists and `Compile[]` share the machine helper.

**Complexity / limits.** One incomplete elliptic integral. `D` in `v` gives `-ds(u | m)/(1 - m + m v^2)` at the inverse `u`, which equals `-1/(sn dn)`. The parameter derivative is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)

## Notes & additional examples

### Notes

`InverseJacobiCN[v, m]` is a `u` with `JacobiCN[u, m] == v`, namely `EllipticF[ArcCos[v], m]`. For `-1 <= v <= 1` and `0 <= m < 1` it is the real solution between 0 and `2 EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- The other real solutions are `4 j K + u` and `4 j K - u` for integers `j`.
- `JacobiCN[InverseJacobiCN[v, m], m]` is not simplified for symbolic `v`.
- See also: `JacobiCN`, `EllipticF`, `ArcCos`.
