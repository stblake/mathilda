# HankelH2

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HankelH2[nu, z]`**

gives the Hankel function of the second kind, BesselJ\[nu, z\] - I BesselY\[nu, z\].

<details>
<summary>Notes</summary>

Principal branches (cut along the negative real axis); exact calls stay unevaluated except at z = 0. Numeric at machine and arbitrary precision, real and complex (the Hankel forms through BesselK where J + I Y would cancel); threads over packed arrays and compiles.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= HankelH2[0, 1.]
Out[1]= 0.765198 - 0.088257*I
```

The definition

```mathematica
In[2]:= BesselJ[0, 1.] - I BesselY[0, 1.]
Out[2]= 0.765198 - 0.088257*I
```

The conjugate of the first kind, for real order and real z > 0

```mathematica
In[3]:= HankelH2[0, 1.] - Conjugate[HankelH1[0, 1.]] // Chop
Out[3]= 0
```

```mathematica
In[4]:= N[HankelH2[2, 3], 30]
Out[4]= 0.486091260585891076907831094115 + 0.160400393484923729675768299538*I
```

A singularity at the origin

```mathematica
In[5]:= HankelH2[1, 0]
Out[5]= ComplexInfinity
```

```mathematica
In[6]:= HankelH2[{0, 1, 2}, 1.]
Out[6]= {0.765198 - 0.088257*I, 0.440051 + 0.781213*I, 0.114903 + 1.65068*I}

In[7]:= FunctionExpand[HankelH2[1/2, x]]
Out[7]= (I Sqrt[2/Pi] Cos[x])/Sqrt[x] + (Sqrt[2/Pi] Sin[x])/Sqrt[x]
```

Small in the lower half plane, and still accurate

```mathematica
In[8]:= HankelH2[1, 1. - 30. I]
Out[8]= -7.25495*^-15 + 1.17346*^-14*I
```

The difference of the two parts cancels completely there

```mathematica
In[9]:= BesselJ[1, 1. - 30. I] - I BesselY[1, 1. - 30. I]
Out[9]= 0.0
```

```mathematica
In[10]:= D[HankelH2[n, x], x]
Out[10]= 1/2 (HankelH2[-1 + n, x] - HankelH2[1 + n, x])
```

A cross product with a simple value

```mathematica
In[11]:= HankelH1[1, 2.] HankelH2[0, 2.] - HankelH1[0, 2.] HankelH2[1, 2.]
Out[11]= 0.0 - 0.63662*I
```

```mathematica
In[12]:= -4 I/(Pi 2.)
Out[12]= 0.0 - 0.63662*I
```

## Implementation notes

**Algorithm.** `builtin_hankelh2` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`:

- For `Im z < 0`, where the function is small and `J - I Y` would cancel, it uses `H2(n, z) = -(2/(Pi i)) Exp[n Pi i/2] K(n, i z)` with the machine kernel for `BesselK`.
- Otherwise it forms `J - I Y` from the two machine Bessel kernels.

A point where these kernels decline is evaluated by Arb at 53 bits (`flint_hankel_sph_d`). Arbitrary precision goes to `flint_num_hankel_sph`, which raises the working precision until the requested digits are certain. The only exact value is `ComplexInfinity` at `z = 0`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel; the result is complex. `HankelH1` and the spherical functions are cases of the same routine, chosen by an index.

**Complexity / limits.** The cost of one or two Bessel functions. `D` in `z` gives `(H(n-1) - H(n+1))/2`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- NIST DLMF, Chapter 10 (Bessel functions), §10.27.8, §10.47 and §10.49.
- Source: [`src/special_functions/hankel_spherical.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hankel_spherical.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_hankel_spherical.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hankel_spherical.c)

## Notes & additional examples

### Notes

`HankelH2[n, z]` is the Hankel function of the second kind, `BesselJ[n, z] - I BesselY[n, z]`. With the time factor `Exp[-I w t]` it describes incoming cylindrical waves; with `Exp[I w t]`, usual in engineering, outgoing ones.

- It decays like `Exp[-I z]` in the lower half plane. The branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` writes half-integer orders in elementary functions.
- See also: `HankelH1`, `BesselJ`, `BesselY`, `SphericalHankelH2`.
