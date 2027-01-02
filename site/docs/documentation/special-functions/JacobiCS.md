# JacobiCS

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiCS[u, m]`**

gives cn(u | m)/sn(u | m).

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiCS[0.8, 0.4]
Out[1]= 1.03092
```

The quotient that defines it

```mathematica
In[2]:= JacobiCN[0.8, 0.4]/JacobiSN[0.8, 0.4]
Out[2]= 1.03092
```

Between the cotangent and the hyperbolic cosecant

```mathematica
In[3]:= {JacobiCS[u, 0], JacobiCS[u, 1]}
Out[3]= {Cot[u], Csch[u]}
```

A pole at the origin

```mathematica
In[4]:= JacobiCS[0, m]
Out[4]= ComplexInfinity
```

It inverts this integral: the value is the argument 0.8

```mathematica
In[5]:= NIntegrate[1/Sqrt[(t^2 + 1) (t^2 + 0.6)], {t, JacobiCS[0.8, 0.4], Infinity}]
Out[5]= 0.8
```

```mathematica
In[6]:= N[JacobiCS[1/2, 3/10], 30]
Out[6]= 1.85655784892073053846359959886

In[7]:= JacobiCS[{0.5, 1., 1.5}, 0.4]
Out[7]= {1.86534, 0.721526, 0.219487}

In[8]:= JacobiCS[0.5 + 0.2 I, 0.3]
Out[8]= 1.5816 - 0.74835*I

In[9]:= D[JacobiCS[u, m], u]
Out[9]= -JacobiDS[u, m] JacobiNS[u, m]
```

Odd in u

```mathematica
In[10]:= JacobiCS[-u, m]
Out[10]= -JacobiCS[u, m]
```

As for the cosecant and cotangent

```mathematica
In[11]:= JacobiNS[0.8, 0.4]^2 - JacobiCS[0.8, 0.4]^2
Out[11]= 1.0
```

## Implementation notes

**Algorithm.** `builtin_jacobi_cs` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Cot[u]`, `m = 1` gives `Csch[u]`, and `u = 0` gives `ComplexInfinity`, also for a machine zero. An argument with a visible minus sign is folded by oddness. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The quotient is formed from `cn` and `sn` of the reduced argument. Because the period is carried in double-double arithmetic, the value stays accurate near the poles at multiples of `2K`, where a small error in `u` would be magnified.

**Calculus.** `D` gives `-ds ns` for the derivative in `u`. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.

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

`JacobiCS[u, m]` is the quotient `cs(u | m) = cn(u | m)/sn(u | m)`, the cotangent of the amplitude. On `0 < u < 2 K` it decreases from `Infinity` to `-Infinity`, with a zero at `K = EllipticK[m]`.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- There are poles at the multiples of `2 EllipticK[m]`. `JacobiCS[0, m]` and `JacobiCS[0., m]` give `ComplexInfinity`.
- See also: `JacobiSC` (the reciprocal), `JacobiDS`, `JacobiNS`.
