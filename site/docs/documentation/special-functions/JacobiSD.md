# JacobiSD

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiSD[u, m]`**

gives sn(u | m)/dn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiSD[0.8, 0.4]
Out[1]= 0.775498
```

The quotient that defines it

```mathematica
In[2]:= JacobiSN[0.8, 0.4]/JacobiDN[0.8, 0.4]
Out[2]= 0.775498
```

```mathematica
In[3]:= {JacobiSD[u, 0], JacobiSD[u, 1], JacobiSD[0, m]}
Out[3]= {Sin[u], Sinh[u], 0}
```

The function cn moved by a quarter period and scaled

```mathematica
In[4]:= JacobiCN[0.8 - EllipticK[0.4], 0.4]/Sqrt[0.6]
Out[4]= 0.775498
```

A negative parameter turns sn into sd

```mathematica
In[5]:= JacobiSN[0.8, -1.]
Out[5]= 0.768313
```

```mathematica
In[6]:= JacobiSD[Sqrt[2.] 0.8, 1/2]/Sqrt[2.]
Out[6]= 0.768313

In[7]:= N[JacobiSD[1/2, 3/10], 30]
Out[7]= 0.491069641178915271329221448244

In[8]:= JacobiSD[{0., 1., 2.}, 0.4]
Out[8]= {0.0, 0.944658, 1.25938}

In[9]:= JacobiSD[0.5 + 0.2 I, 0.3]
Out[9]= 0.49593 + 0.189704*I

In[10]:= D[JacobiSD[u, m], u]
Out[10]= JacobiCD[u, m] JacobiND[u, m]
```

Odd in u

```mathematica
In[11]:= JacobiSD[-u, m]
Out[11]= -JacobiSD[u, m]
```

## Implementation notes

**Algorithm.** `builtin_jacobi_sd` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Sin[u]`, `m = 1` gives `Sinh[u]`, and `u = 0` gives 0. An argument with a visible minus sign is folded by oddness. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The quotient is formed from `sn` and `dn`. The same function carries the negative-parameter case of `sn`: `sn(u | m) = sd(u sqrt(1 - m) | -m/(1 - m))/sqrt(1 - m)` for `m < 0`.

**Calculus.** `D` gives `cd nd` for the derivative in `u`, and `Series` gives the Taylor series at 0. The parameter derivative is left inert.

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

`JacobiSD[u, m]` is the quotient `sd(u | m) = sn(u | m)/dn(u | m)`. It equals `cn(u - K | m)/Sqrt[1 - m]` with `K = EllipticK[m]`. `JacobiSD[Sqrt[2] x, 1/2]/Sqrt[2]` is the lemniscate sine of `x`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` it has no poles. It oscillates between `-1/Sqrt[1 - m]` and `1/Sqrt[1 - m]` with period `4 EllipticK[m]`.
- See also: `JacobiDS` (the reciprocal), `JacobiSN`, `JacobiND`.
