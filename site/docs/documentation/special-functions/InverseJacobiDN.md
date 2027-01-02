# InverseJacobiDN

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseJacobiDN[v, m]`**

gives the inverse of JacobiDN: EllipticF\[ArcSin\[Sqrt\[(1 - v^2)/m\]\], m\].

<details>
<summary>Notes</summary>

Real on the principal interval through a machine Carlson kernel; complex beyond it with EllipticF's branches; compiles.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= InverseJacobiDN[0.9, 0.3]
Out[1]= 0.956626
```

The integral it stands for

```mathematica
In[2]:= NIntegrate[1/Sqrt[(1 - t^2) (t^2 - 0.7)], {t, 0.9, 1}]
Out[2]= 0.956626
```

```mathematica
In[3]:= JacobiDN[InverseJacobiDN[0.9, 0.3], 0.3]
Out[3]= 0.9

In[4]:= {InverseJacobiDN[1, m], InverseJacobiDN[v, 1]}
Out[4]= {0, ArcSech[v]}

In[5]:= N[InverseJacobiDN[9/10, 3/10], 30]
Out[5]= 0.956625600683233198301078937889

In[6]:= InverseJacobiDN[{0.85, 0.9, 0.95, 1.}, 0.3]
Out[6]= {1.3841, 0.956626, 0.617475, 0.0}
```

Below Sqrt[1 - m] no real solution exists

```mathematica
In[7]:= InverseJacobiDN[0.5, 0.3]
Out[7]= 1.71389 + 1.40275*I
```

```mathematica
In[8]:= Chop[JacobiDN[InverseJacobiDN[0.5, 0.3], 0.3]]
Out[8]= 0.5

In[9]:= D[InverseJacobiDN[v, m], v]
Out[9]= -JacobiCS[InverseJacobiDN[v, m], m]/(-1 + m + v^2)
```

At m = 0 the function dn is constant, so there is no inverse

```mathematica
In[10]:= InverseJacobiDN[v, 0]
Out[10]= InverseJacobiDN[v, 0]
```

## Implementation notes

**Algorithm.** `builtin_inv_jacobi_dn` calls `jac_builtin`. For real machine arguments with `0 < m < 1` there are two cases in `sf_machine_jacobi`:

- `Sqrt[1 - m] <= v <= 1`: `jac_inverse` computes `EllipticF` at `asin(sqrt((1 - v)(1 + v)/m))`. The factored form keeps the digits when `v` is near 1.
- `0 <= v < Sqrt[1 - m]`: the value is `K(m) + i y`, where `y` is `EllipticF` with parameter `1 - m` at the angle whose squared sine is `(1 - m - v^2)/((1 - m)(1 - v^2))`.

The exact rules are: `v = 1` gives 0 and `m = 1` gives `ArcSech[v]`. At `m = 0` only `v = 1` has an inverse, and other `v` stay unevaluated.

Other inexact calls evaluate the same two formulas as expressions in `EllipticF` and `EllipticK`, which supplies arbitrary precision and complex arguments.

**Data structures.** Doubles on the machine path, ordinary expressions otherwise. Packed lists and `Compile[]` share the machine helper.

**Complexity / limits.** At most two elliptic integrals. `D` in `v` gives `-cs(u | m)/(-1 + m + v^2)` at the inverse `u`, which equals `-1/(m sn cn)`. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)
- Tests: [`tests/test_numeric_tower_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_review.c)

## Notes & additional examples

### Notes

`InverseJacobiDN[v, m]` is a `u` with `JacobiDN[u, m] == v`, namely `EllipticF[ArcSin[Sqrt[(1 - v^2)/m]], m]`. For `0 < m < 1` the function `dn` takes only the values from `Sqrt[1 - m]` to 1 on the real line. For those `v` the result is the real solution between 0 and `EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- For `0 <= v < Sqrt[1 - m]` the result is `K + I y` with real `y > 0`, on the line where `dn` runs down from `Sqrt[1 - m]` to 0.
- See also: `JacobiDN`, `EllipticF`, `ArcSech`.
