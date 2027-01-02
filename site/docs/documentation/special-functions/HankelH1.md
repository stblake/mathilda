# HankelH1

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HankelH1[nu, z]`**

gives the Hankel function of the first kind, BesselJ\[nu, z\] + I BesselY\[nu, z\].

<details>
<summary>Notes</summary>

Principal branches (cut along the negative real axis); exact calls stay unevaluated except at z = 0. Numeric at machine and arbitrary precision, real and complex (the Hankel forms through BesselK where J + I Y would cancel); threads over packed arrays and compiles.

</details>

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= HankelH1[2.5, 3.]
Out[1]= 0.41271 - 0.369041*I

In[2]:= SphericalBesselJ[2.5, -2.]
Out[2]= 0.0 + 0.114273*I

In[3]:= D[SphericalBesselJ[n, z], z]
Out[3]= -SphericalBesselJ[n, z]/(2 z) + 1/2 (SphericalBesselJ[-1 + n, z] - SphericalBesselJ[1 + n, z])
```

### Applications (13)

```mathematica
In[4]:= HankelH1[0, 1.]
Out[4]= 0.765198 + 0.088257*I
```

The definition

```mathematica
In[5]:= BesselJ[0, 1.] + I BesselY[0, 1.]
Out[5]= 0.765198 + 0.088257*I
```

```mathematica
In[6]:= N[HankelH1[1, 2], 30]
Out[6]= 0.576724807756873387202448242269 - 0.107032431540937546888370772277*I
```

A singularity at the origin

```mathematica
In[7]:= HankelH1[0, 0]
Out[7]= ComplexInfinity
```

```mathematica
In[8]:= HankelH1[{0, 1, 2}, 1.]
Out[8]= {0.765198 + 0.088257*I, 0.440051 - 0.781213*I, 0.114903 - 1.65068*I}
```

Half-integer orders are elementary

```mathematica
In[9]:= {HankelH1[1/2, 2.], -I Sqrt[2/(Pi 2.)] Exp[2. I]}
Out[9]= {0.513016 + 0.234786*I, 0.513016 + 0.234786*I}
```

```mathematica
In[10]:= FunctionExpand[HankelH1[1/2, x]]
Out[10]= -(I Sqrt[2/Pi] Cos[x])/Sqrt[x] + (Sqrt[2/Pi] Sin[x])/Sqrt[x]
```

Small in the upper half plane, and still accurate

```mathematica
In[11]:= HankelH1[1, 1. + 40. I]
Out[11]= -2.86411*^-19 - 4.58797*^-19*I
```

The sum of the two parts cancels completely there

```mathematica
In[12]:= BesselJ[1, 1. + 40. I] + I BesselY[1, 1. + 40. I]
Out[12]= 0.0
```

```mathematica
In[13]:= D[HankelH1[n, x], x]
Out[13]= 1/2 (HankelH1[-1 + n, x] - HankelH1[1 + n, x])
```

Close to 1: an outgoing wave for large x

```mathematica
In[14]:= HankelH1[0, 50.]/(Sqrt[2/(50. Pi)] Exp[I (50. - Pi/4)])
Out[14]= 0.999972 - 0.00249941*I
```

On the imaginary axis it is a Macdonald function

```mathematica
In[15]:= 2 BesselK[0, 1.]/(Pi I)
Out[15]= 0.0 - 0.268032*I
```

```mathematica
In[16]:= HankelH1[0, 1. I]
Out[16]= 0.0 - 0.268032*I
```

## Implementation notes

**Algorithm.** `builtin_hankelh1` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`, which has two ways to compute the value:

- For `Im z > 0`, where the function is small and `J + I Y` would cancel, it uses `H1(n, z) = (2/(Pi i)) Exp[-n Pi i/2] K(n, -i z)` with the machine kernel for `BesselK`.
- Otherwise it forms `J + I Y` from the two machine Bessel kernels. For real order and real positive `z` the two parts are the real and imaginary parts, so nothing cancels.

A point where these kernels decline is evaluated by Arb at 53 bits (`flint_hankel_sph_d`). Arbitrary precision goes to `flint_num_hankel_sph`, which raises the working precision until the requested digits are certain. The only exact value is `ComplexInfinity` at `z = 0`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel; the result is complex.

**Complexity / limits.** The cost of one or two Bessel functions. `D` in `z` gives `(H(n-1) - H(n+1))/2`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [NDArray](../../linear-algebra/NDArray/), [TimeConstrained](../../time-and-date/TimeConstrained/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, Chapter 10 (Bessel functions), §10.27.8, §10.47 and §10.49.
- Source: [`src/special_functions/hankel_spherical.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hankel_spherical.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_audit_special_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_special_functions.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)
- Tests: [`tests/test_hankel_spherical.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hankel_spherical.c)
- Tests: [`tests/test_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series.c)

## Notes & additional examples

### Notes

`HankelH1[n, z]` is the Hankel function of the first kind, `BesselJ[n, z] + I BesselY[n, z]`. The order `n` can be any real or complex number. With the time factor `Exp[-I w t]` it describes outgoing cylindrical waves.

- It decays like `Exp[I z]` in the upper half plane. The branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` writes half-integer orders in elementary functions.
- See also: `HankelH2`, `BesselJ`, `BesselY`, `BesselK`, `SphericalHankelH1`.
