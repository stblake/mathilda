# SphericalBesselY

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SphericalBesselY[n, z]`**

gives the spherical Bessel function y\_n(z) = Sqrt\[Pi\]/Sqrt\[2 z\] BesselY\[n+1/2, z\] (principal square roots: on the cut z \< 0 this differs in sign from Sqrt\[Pi/(2 z)\]).

<details>
<summary>Notes</summary>

Principal branches (cut along the negative real axis); exact calls stay unevaluated except at z = 0. Numeric at machine and arbitrary precision, real and complex (the Hankel forms through BesselK where J + I Y would cancel); threads over packed arrays and compiles.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Order 0 is -Cos[x]/x

```mathematica
In[1]:= {SphericalBesselY[0, 1.], -Cos[1.]}
Out[1]= {-0.540302, -0.540302}
```

```mathematica
In[2]:= SphericalBesselY[{0, 1, 2, 3}, 2.]
Out[2]= {0.208073, -0.350612, -0.733991, -1.48437}
```

A pole at the origin

```mathematica
In[3]:= SphericalBesselY[1, 0]
Out[3]= ComplexInfinity
```

The definition, for order 2

```mathematica
In[4]:= Sqrt[Pi/(2 2.)] BesselY[5/2, 2.]
Out[4]= -0.733991
```

```mathematica
In[5]:= FunctionExpand[SphericalBesselY[1, x]]
Out[5]= -Cos[x]/x^2 - Sin[x]/x

In[6]:= N[SphericalBesselY[2, 3], 30]
Out[6]= -0.267038335264499175649486666432
```

Parity (-1)^(n+1) for integer order

```mathematica
In[7]:= SphericalBesselY[1, -2.]
Out[7]= -0.350612
```

```mathematica
In[8]:= SphericalBesselY[1, 2. + I]
Out[8]= -0.215401 + 0.501736*I

In[9]:= D[SphericalBesselY[n, x], x]
Out[9]= -SphericalBesselY[n, x]/(2 x) + 1/2 (SphericalBesselY[-1 + n, x] - SphericalBesselY[1 + n, x])
```

The cross product is 1/x^2

```mathematica
In[10]:= SphericalBesselJ[1, 2.] SphericalBesselY[0, 2.] - SphericalBesselJ[0, 2.] SphericalBesselY[1, 2.]
Out[10]= 0.25
```

Hard-sphere scattering: the s-wave phase shift has modulus k a = 0.5

```mathematica
In[11]:= Tan[-ArcTan[SphericalBesselJ[0, 0.5]/SphericalBesselY[0, 0.5]]]
Out[11]= 0.546302
```

```mathematica
In[12]:= Tan[0.5]
Out[12]= 0.546302
```

## Implementation notes

**Algorithm.** `builtin_sphericalbessely` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`:

- Integer order, real argument: upward recurrence from `-cos(x)/x` and `-cos(x)/x^2 - sin(x)/x` (`hs_sph_int`). `y` is the growing solution of the recurrence, so this is stable for every order.
- Any other case: `Sqrt[Pi]/Sqrt[2 z]` times the machine `BesselY` kernel at order `n + 1/2`.
- A negative real argument with integer order is folded by parity first.

A point where the kernels decline, for example through overflow, is evaluated by Arb at 53 bits. Arbitrary precision goes to `flint_num_hankel_sph`. The only exact value is `ComplexInfinity` at `z = 0`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** `O(n)` operations for the recurrence, otherwise one Bessel function. `D` in `z` gives `-f(n)/(2z) + (f(n-1) - f(n+1))/2`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.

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

`SphericalBesselY[n, z]` is the spherical Bessel function of the second kind, `Sqrt[Pi/(2 z)] BesselY[n + 1/2, z]`, also called the spherical Neumann function. It is singular at the origin, where it behaves like `-(2 n - 1)!!/z^(n + 1)`.

- For integer `n` a negative real argument follows from `y_n(-z) = (-1)^(n + 1) y_n(z)`. For other orders the branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` gives the elementary form for integer `n`.
- See also: `SphericalBesselJ`, `SphericalHankelH1`, `BesselY`.
