# SphericalHankelH1

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SphericalHankelH1[n, z]`**

gives SphericalBesselJ\[n, z\] + I SphericalBesselY\[n, z\].

<details>
<summary>Notes</summary>

Principal branches (cut along the negative real axis); exact calls stay unevaluated except at z = 0. Numeric at machine and arbitrary precision, real and complex (the Hankel forms through BesselK where J + I Y would cancel); threads over packed arrays and compiles.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= SphericalHankelH1[0, 1.]
Out[1]= 0.841471 - 0.540302*I
```

Order 0 is -I Exp[I x]/x

```mathematica
In[2]:= -I Exp[1. I]
Out[2]= 0.841471 - 0.540302*I
```

The definition

```mathematica
In[3]:= SphericalBesselJ[2, 1.5] + I SphericalBesselY[2, 1.5]
Out[3]= 0.127349 - 1.34571*I
```

```mathematica
In[4]:= SphericalHankelH1[2, 1.5]
Out[4]= 0.127349 - 1.34571*I

In[5]:= N[SphericalHankelH1[1, 2], 30]
Out[5]= 0.435397774979991617347789081228 - 0.350612004276055250948617875581*I
```

A pole at the origin

```mathematica
In[6]:= SphericalHankelH1[2, 0]
Out[6]= ComplexInfinity
```

```mathematica
In[7]:= SphericalHankelH1[{0, 1, 2}, 2.]
Out[7]= {0.454649 + 0.208073*I, 0.435398 - 0.350612*I, 0.198448 - 0.733991*I}

In[8]:= FunctionExpand[SphericalHankelH1[1, x]]
Out[8]= -(I Cos[x])/x^2 - Cos[x]/x + Sin[x]/x^2 - (I Sin[x])/x
```

Small in the upper half plane, and still accurate

```mathematica
In[9]:= SphericalHankelH1[1, 1. + 30. I]
Out[9]= -2.76886*^-15 + 1.64622*^-15*I
```

```mathematica
In[10]:= D[SphericalHankelH1[n, x], x]
Out[10]= -SphericalHankelH1[n, x]/(2 x) + 1/2 (SphericalHankelH1[-1 + n, x] - SphericalHankelH1[1 + n, x])
```

The squared modulus is a polynomial in 1/x

```mathematica
In[11]:= {Abs[SphericalHankelH1[1, 2.]]^2, 1/2.^2 + 1/2.^4}
Out[11]= {0.3125, 0.3125}
```

## Implementation notes

**Algorithm.** `builtin_sphericalhankelh1` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`:

- Integer order, real argument: `j + i y`, each from its own routine. They are the real and imaginary parts, so nothing cancels.
- Integer order up to 20, complex argument: the finite closed sum `Exp[i z]/z` times a polynomial in `i/z`.
- Any other case: `Sqrt[Pi]/Sqrt[2 z]` times the `HankelH1` kernel at order `n + 1/2`. That kernel uses `BesselK` in the upper half plane, where `J + i Y` would cancel.

A point where the kernels decline is evaluated by Arb at 53 bits. Arbitrary precision goes to `flint_num_hankel_sph`. The only exact value is `ComplexInfinity` at `z = 0`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel; the result is complex.

**Complexity / limits.** `O(n)` operations for integer order, otherwise one or two Bessel functions. `D` in `z` gives `-f(n)/(2z) + (f(n-1) - f(n+1))/2`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 10 (Bessel functions), §10.27.8, §10.47 and §10.49.
- Source: [`src/special_functions/hankel_spherical.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hankel_spherical.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_hankel_spherical.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hankel_spherical.c)

## Notes & additional examples

### Notes

`SphericalHankelH1[n, z]` is the spherical Hankel function of the first kind, `SphericalBesselJ[n, z] + I SphericalBesselY[n, z]`, equal to `Sqrt[Pi/(2 z)] HankelH1[n + 1/2, z]`. With the time factor `Exp[-I w t]` it describes outgoing spherical waves.

- For integer `n` it is `Exp[I z]/z` times a polynomial in `1/z`. `FunctionExpand` writes it out.
- It decays like `Exp[I z]/z` in the upper half plane.
- Exact nonzero arguments stay symbolic.
- See also: `SphericalHankelH2`, `SphericalBesselJ`, `SphericalBesselY`, `HankelH1`.
