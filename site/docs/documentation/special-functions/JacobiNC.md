# JacobiNC

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiNC[u, m]`**

gives 1/cn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiNC[0.8, 0.4]
Out[1]= 1.39317
```

The reciprocal of cn

```mathematica
In[2]:= 1/JacobiCN[0.8, 0.4]
Out[2]= 1.39317
```

```mathematica
In[3]:= {JacobiNC[u, 0], JacobiNC[u, 1], JacobiNC[0, m]}
Out[3]= {Sec[u], Cosh[u], 1}
```

Jacobi's imaginary transformation: cn(i u | 1 - m) = nc(u | m)

```mathematica
In[4]:= JacobiCN[0.8 I, 0.6]
Out[4]= 1.39317
```

As for the secant and tangent

```mathematica
In[5]:= JacobiNC[0.8, 0.4]^2 - JacobiSC[0.8, 0.4]^2
Out[5]= 1.0
```

```mathematica
In[6]:= N[JacobiNC[1/2, 3/10], 30]
Out[6]= 1.13583607093558938629122688705

In[7]:= JacobiNC[{0., 0.5, 1.}, 0.4]
Out[7]= {1.0, 1.13464, 1.70905}

In[8]:= JacobiNC[0.5 + 0.2 I, 0.3]
Out[8]= 1.10463 + 0.11432*I

In[9]:= D[JacobiNC[u, m], u]
Out[9]= JacobiDC[u, m] JacobiSC[u, m]

In[10]:= Series[JacobiNC[u, m], {u, 0, 4}]
Out[10]= 1 + 1/2 u^2 + (5/24 - 1/6 m) u^4 + O[u]^5
```

Even in u

```mathematica
In[11]:= JacobiNC[-u, m]
Out[11]= JacobiNC[u, m]
```

## Implementation notes

**Algorithm.** `builtin_jacobi_nc` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Sec[u]`, `m = 1` gives `Cosh[u]`, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The value is the reciprocal of `cn`. Near a zero of `cn` the kernel works with the small distance from the odd multiple of `K`, so values close to the pole keep their relative accuracy.

**Calculus.** `D` gives `sc dc` for the derivative in `u`, and `Series` gives the Taylor series. The parameter derivative is left inert.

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

`JacobiNC[u, m]` is `nc(u | m) = 1/cn(u | m)`, the secant of the amplitude. It satisfies `y'' = (2 m - 1) y + 2 (1 - m) y^3`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the odd multiples of `EllipticK[m]`, the zeros of `cn`.
- See also: `JacobiCN`, `JacobiSC`, `JacobiDC`.
