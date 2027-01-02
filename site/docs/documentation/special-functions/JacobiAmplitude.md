# JacobiAmplitude

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiAmplitude[u, m]`**

gives the amplitude am(u | m): Sin\[am\] = JacobiSN\[u, m\], Cos\[am\] = JacobiCN\[u, m\], continuous in u (am(u + 4K) = am(u) + 2 Pi); the inverse of EllipticF\[phi, m\] in phi.

<details>
<summary>Notes</summary>

Exact at u = 0, m = 0, 1; numeric at machine and arbitrary precision, real and complex; threads over packed arrays and compiles. D in u: DLMF 22.13; inert in m.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiAmplitude[1., 0.3]
Out[1]= 0.959267
```

The inverse of EllipticF in its first argument

```mathematica
In[2]:= EllipticF[JacobiAmplitude[1., 0.3], 0.3]
Out[2]= 1.0
```

Its sine is sn

```mathematica
In[3]:= {Sin[JacobiAmplitude[1., 0.3]], JacobiSN[1., 0.3]}
Out[3]= {0.818771, 0.818771}
```

```mathematica
In[4]:= {JacobiAmplitude[u, 0], JacobiAmplitude[u, 1], JacobiAmplitude[0, m]}
Out[4]= {u, 2 ArcTan[Tanh[1/2 u]], 0}

In[5]:= N[JacobiAmplitude[2, 1/2], 30]
Out[5]= 1.67416392204823915765359550038
```

Grows without jumps

```mathematica
In[6]:= JacobiAmplitude[{1., 10., 20.}, 0.3]
Out[6]= {0.959267, 9.14256, 18.2914}
```

One turn for each period 4 K

```mathematica
In[7]:= JacobiAmplitude[1. + 4 EllipticK[0.3], 0.3] - JacobiAmplitude[1., 0.3] - 2 Pi // Chop
Out[7]= 0
```

```mathematica
In[8]:= D[JacobiAmplitude[u, m], u]
Out[8]= JacobiDN[u, m]

In[9]:= Series[JacobiAmplitude[u, m], {u, 0, 5}]
Out[9]= u - 1/6 m u^3 + 1/120 (4 m + m^2) u^5 + O[u]^6
```

Odd in u

```mathematica
In[10]:= JacobiAmplitude[-u, m]
Out[10]= -JacobiAmplitude[u, m]
```

A pendulum that goes over the top: angle 2 am(w t/2 | 4/w^2)

```mathematica
In[11]:= NDSolveValue[{y''[t] == -Sin[y[t]], y[0] == 0, y'[0] == 3}, y[4], {t, 0, 4}] - 2 JacobiAmplitude[1.5 4, 4/9] // Chop[#, 10^-4] &
Out[11]= 0
```

## Implementation notes

**Algorithm.** `builtin_jacobi_am` calls `jac_builtin`. The exact rules are `am(u | 0) = u`, `am(u | 1) = 2 ArcTan[Tanh[u/2]]` and `am(0 | m) = 0`; a visible minus sign is folded by oddness.

Machine numbers go to `sf_machine_jacobi`:

- For real `u` and `0 <= m <= 1`, `jac_real` takes off whole periods `4K` (computed in double-double arithmetic), runs the arithmetic-geometric mean recurrence for the angle, and adds `2 Pi` for each period removed. That makes the result continuous.
- For a complex `u` or a real `m` outside `[0, 1]` the angle is `-i log(cn + i sn)`, moved by the multiple of `2 Pi` nearest to `Pi Re(u)/(2 Re K)`.
- For very large real `u`, where the periodic part is below rounding, the result is the linear term `Pi u/(2K)`.
- Anything else goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`.

**Data structures.** Doubles and double-double pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** Constant time at machine precision. `D` gives `dn` in `u`; the parameter derivative is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20.
- Source: [`src/special_functions/jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobi_elliptic.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_dsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve.c)
- Tests: [`tests/test_jacobi_elliptic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobi_elliptic.c)

## Notes & additional examples

### Notes

`JacobiAmplitude[u, m]` is the amplitude `am(u | m)`, the angle `phi` with `u = EllipticF[phi, m]`. Then `Sin[phi]` is `sn`, `Cos[phi]` is `cn`, and the derivative in `u` is `dn`. Angles are in radians.

- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- `m = 0` gives circular functions and `m = 1` hyperbolic ones. Other exact arguments stay symbolic; use `N` for a value.
- The derivative in `m` is not evaluated.
- For real `u` and `0 <= m < 1` the function is continuous and increasing, and `am(u + 4 K) = am(u) + 2 Pi`. It is not reduced to `(-Pi, Pi]`.
- `Sin[JacobiAmplitude[u, m]]` is not rewritten to `JacobiSN[u, m]`.
- See also: `EllipticF`, `JacobiSN`, `JacobiCN`, `JacobiDN`.
