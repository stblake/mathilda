# SphericalBesselJ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SphericalBesselJ[n, z]`**

gives the spherical Bessel function j\_n(z) = Sqrt\[Pi\]/Sqrt\[2 z\] BesselJ\[n+1/2, z\] (principal square roots: on the cut z \< 0 this differs in sign from Sqrt\[Pi/(2 z)\]).

<details>
<summary>Notes</summary>

Principal branches (cut along the negative real axis); exact calls stay unevaluated except at z = 0. Numeric at machine and arbitrary precision, real and complex (the Hankel forms through BesselK where J + I Y would cancel); threads over packed arrays and compiles.

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Order 0 is Sin[x]/x

```mathematica
In[1]:= {SphericalBesselJ[0, 1.], Sin[1.]}
Out[1]= {0.841471, 0.841471}
```

```mathematica
In[2]:= SphericalBesselJ[{0, 1, 2, 3}, 2.]
Out[2]= {0.454649, 0.435398, 0.198448, 0.0607221}
```

Exact values at the origin

```mathematica
In[3]:= {SphericalBesselJ[0, 0], SphericalBesselJ[1, 0]}
Out[3]= {1, 0}
```

The definition, for order 2

```mathematica
In[4]:= Sqrt[Pi/(2 2.)] BesselJ[5/2, 2.]
Out[4]= 0.198448
```

```mathematica
In[5]:= FunctionExpand[SphericalBesselJ[1, x]]
Out[5]= -Cos[x]/x + Sin[x]/x^2

In[6]:= N[SphericalBesselJ[2, 3], 30]
Out[6]= 0.298637497075733547512580975398
```

Parity (-1)^n for integer order

```mathematica
In[7]:= SphericalBesselJ[1, -2.]
Out[7]= -0.435398
```

```mathematica
In[8]:= SphericalBesselJ[2, 1. + I]
Out[8]= 0.0190156 + 0.132276*I

In[9]:= D[SphericalBesselJ[n, x], x]
Out[9]= -SphericalBesselJ[n, x]/(2 x) + 1/2 (SphericalBesselJ[-1 + n, x] - SphericalBesselJ[1 + n, x])
```

A plane wave as a sum of spherical waves

```mathematica
In[10]:= Sum[(2 n + 1) I^n SphericalBesselJ[n, 2.] LegendreP[n, 0.3], {n, 0, 20}]
Out[10]= 0.825336 + 0.564642*I
```

```mathematica
In[11]:= Exp[2. 0.3 I]
Out[11]= 0.825336 + 0.564642*I
```

First p-wave level of a particle in a spherical box

```mathematica
In[12]:= FindRoot[SphericalBesselJ[1, x], {x, 4.5}]
Out[12]= {x -> 4.49341}
```

## Implementation notes

**Algorithm.** `builtin_sphericalbesselj` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`:

- Integer order with `n < x`, real argument: upward recurrence from `sin(x)/x` and `sin(x)/x^2 - cos(x)/x` (`hs_sph_int`). It is stable while the order is below `x`.
- Any other case: `Sqrt[Pi]/Sqrt[2 z]` times the machine `BesselJ` kernel at order `n + 1/2`.
- A negative real argument with integer order is folded by parity first.

A point where the kernels decline is evaluated by Arb at 53 bits. Arbitrary precision goes to `flint_num_hankel_sph`. Exact values exist only at `z = 0`: 1 for order 0, and 0 for positive integer order.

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
- Tests: [`tests/test_numeric_tower_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_review.c)

## Notes & additional examples

### Notes

`SphericalBesselJ[n, z]` is the spherical Bessel function of the first kind, `Sqrt[Pi/(2 z)] BesselJ[n + 1/2, z]`. It is the solution of the radial Helmholtz equation that is finite at the origin.

- For a non-negative integer `n` it is entire, and a negative real argument follows from `j_n(-z) = (-1)^n j_n(z)`. For other orders the branch cut is the negative real axis.
- Exact nonzero arguments stay symbolic. `FunctionExpand` gives the elementary form for integer `n`.
- See also: `SphericalBesselY`, `SphericalHankelH1`, `BesselJ`.
