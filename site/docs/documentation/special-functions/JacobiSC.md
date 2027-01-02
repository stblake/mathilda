# JacobiSC

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiSC[u, m]`**

gives sn(u | m)/cn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiSC[0.8, 0.4]
Out[1]= 0.970008
```

The tangent of the amplitude

```mathematica
In[2]:= Tan[JacobiAmplitude[0.8, 0.4]]
Out[2]= 0.970008
```

```mathematica
In[3]:= {JacobiSC[u, 0], JacobiSC[u, 1], JacobiSC[0, m]}
Out[3]= {Tan[u], Sinh[u], 0}
```

Jacobi's imaginary transformation: sn(i u | 1 - m) = i sc(u | m)

```mathematica
In[4]:= JacobiSN[0.8 I, 0.6]
Out[4]= 0.0 + 0.970008*I
```

It inverts this integral: the value is the argument 0.8

```mathematica
In[5]:= NIntegrate[1/Sqrt[(1 + t^2) (1 + 0.6 t^2)], {t, 0, JacobiSC[0.8, 0.4]}]
Out[5]= 0.8
```

```mathematica
In[6]:= N[JacobiSC[1/2, 3/10], 30]
Out[6]= 0.538631209677268185117466291202

In[7]:= JacobiSC[{0., 0.5, 1.}, 0.4]
Out[7]= {0.0, 0.536095, 1.38595}

In[8]:= JacobiSC[0.5 + 0.2 I, 0.3]
Out[8]= 0.516612 + 0.244441*I

In[9]:= D[JacobiSC[u, m], u]
Out[9]= JacobiDC[u, m] JacobiNC[u, m]
```

Odd in u

```mathematica
In[10]:= JacobiSC[-u, m]
Out[10]= -JacobiSC[u, m]
```

A solution of this equation

```mathematica
In[11]:= NDSolveValue[{y'[x] == Sqrt[(1 + y[x]^2) (1 + 0.6 y[x]^2)], y[0] == 0}, y[1], {x, 0, 1}] - JacobiSC[1., 0.4] // Chop[#, 10^-5] &
Out[11]= 0
```

## Implementation notes

**Algorithm.** `builtin_jacobi_sc` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Tan[u]`, `m = 1` gives `Sinh[u]`, and `u = 0` gives 0. An argument with a visible minus sign is folded by oddness. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The quotient is formed from `sn` and `cn`. Both keep their relative accuracy near their own zeros, so `sc` is accurate near its zeros and near its poles.

**Calculus.** `D` gives `dc nc` for the derivative in `u`, and `Series` gives the Taylor series at 0. The parameter derivative is left inert.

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

`JacobiSC[u, m]` is the quotient `sc(u | m) = sn(u | m)/cn(u | m)`, the tangent of the amplitude. It solves `y'^2 = (1 + y^2) (1 + (1 - m) y^2)` with `y(0) = 0`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the odd multiples of `EllipticK[m]` and zeros at the even ones. The real period is `2 EllipticK[m]`.
- See also: `JacobiCS` (the reciprocal), `JacobiNC`, `JacobiAmplitude`.
