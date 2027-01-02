# JacobiDC

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiDC[u, m]`**

gives dn(u | m)/cn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

```mathematica
In[1]:= JacobiDC[0.8, 0.4]
Out[1]= 1.25082
```

The quotient that defines it

```mathematica
In[2]:= JacobiDN[0.8, 0.4]/JacobiCN[0.8, 0.4]
Out[2]= 1.25082
```

```mathematica
In[3]:= {JacobiDC[u, 0], JacobiDC[u, 1], JacobiDC[0, m]}
Out[3]= {Sec[u], 1, 1}
```

It inverts this integral: the value is the argument 0.8

```mathematica
In[4]:= NIntegrate[1/Sqrt[(t^2 - 1) (t^2 - 0.4)], {t, 1, JacobiDC[0.8, 0.4]}]
Out[4]= 0.8
```

The function ns seen from the other end of the quarter period

```mathematica
In[5]:= JacobiNS[EllipticK[0.4] - 0.8, 0.4]
Out[5]= 1.25082
```

```mathematica
In[6]:= N[JacobiDC[1/2, 3/10], 30]
Out[6]= 1.09685300110218874804561041703

In[7]:= JacobiDC[{0., 0.5, 1.}, 0.4]
Out[7]= {1.0, 1.08279, 1.46715}

In[8]:= JacobiDC[0.5 + 0.2 I, 0.3]
Out[8]= 1.07321 + 0.0823666*I

In[9]:= D[JacobiDC[u, m], u]
Out[9]= (1 - m) JacobiNC[u, m] JacobiSC[u, m]
```

Even in u

```mathematica
In[10]:= JacobiDC[-u, m]
Out[10]= JacobiDC[u, m]
```

## Implementation notes

**Algorithm.** `builtin_jacobi_dc` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Sec[u]`, `m = 1` gives 1, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The quotient is formed from `dn` and `cn`. Near the pole at `K` the reduced argument is the small distance from `K`, so `cn` in the denominator keeps its relative accuracy. An exact hit on the pole gives a non-finite value, which the kernel declines.

**Calculus.** `D` gives `(1 - m) sc nc` for the derivative in `u`. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

## Notes & additional examples

### Notes

`JacobiDC[u, m]` is the quotient `dc(u | m) = dn(u | m)/cn(u | m)`. It starts at 1 for `u = 0` and grows to a pole at `u = K`, with `K = EllipticK[m]`. It equals `ns(K - u | m)`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the odd multiples of `EllipticK[m]`. Between two of them the function is at least 1 in absolute value when `0 <= m < 1`.
- See also: `JacobiCD` (the reciprocal), `JacobiNC`, `JacobiSC`.
