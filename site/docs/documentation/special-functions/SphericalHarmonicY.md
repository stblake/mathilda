# SphericalHarmonicY

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SphericalHarmonicY[l, m, theta, phi]`**

gives the spherical harmonic Y\_l^m(theta, phi) (Condon-Shortley phase) as an explicit trigonometric expression, for integer l \>= 0 and |m| \<= l.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (13)

```mathematica
In[1]:= SphericalHarmonicY[0, 0, t, p]
Out[1]= 1/(2 Sqrt[Pi])

In[2]:= SphericalHarmonicY[1, 0, t, p]
Out[2]= Sqrt[3/(4 Pi)] Cos[t]
```

The minus sign is the Condon-Shortley phase

```mathematica
In[3]:= SphericalHarmonicY[1, 1, t, p]
Out[3]= -E^(I p) Sqrt[3/(8 Pi)] Sin[t]
```

```mathematica
In[4]:= SphericalHarmonicY[2, 1, t, p]
Out[4]= -3 E^(I p) Sqrt[5/(24 Pi)] Cos[t] Sin[t]
```

Zero when the order exceeds the degree

```mathematica
In[5]:= SphericalHarmonicY[2, 3, t, p]
Out[5]= 0
```

```mathematica
In[6]:= SphericalHarmonicY[3, 2, 0.5, 1.2]
Out[6]= -0.152011 + 0.139244*I
```

Normalised over the sphere

```mathematica
In[7]:= Integrate[SphericalHarmonicY[2, 0, t, p]^2 Sin[t], {t, 0, Pi}, {p, 0, 2 Pi}]
Out[7]= 1
```

Different degrees are orthogonal

```mathematica
In[8]:= Integrate[SphericalHarmonicY[1, 0, t, p] SphericalHarmonicY[3, 0, t, p] Sin[t], {t, 0, Pi}, {p, 0, 2 Pi}]
Out[8]= 0
```

The sum over orders does not depend on the angles

```mathematica
In[9]:= Sum[Abs[SphericalHarmonicY[2, m, 0.4, 0.9]]^2, {m, -2, 2}]
Out[9]= 0.397887
```

```mathematica
In[10]:= N[5/(4 Pi)]
Out[10]= 0.397887

In[11]:= N[SphericalHarmonicY[4, 1, 1, 2], 20]
Out[11]= -0.085616051680567445591 + 0.18707448585709823458*I
```

A high degree at a machine angle

```mathematica
In[12]:= SphericalHarmonicY[60, 0, 0.5, 0.]
Out[12]= -0.172343
```

A symbolic degree stays

```mathematica
In[13]:= SphericalHarmonicY[l, m, t, p]
Out[13]= SphericalHarmonicY[l, m, t, p]
```

## Implementation notes

**Algorithm.** `builtin_sphericalharmonicy` needs integers for the degree `l` and the order `m`. It returns 0 when `|m| > l >= 0` and stays unevaluated for `l < 0` or `l > 200`. For a machine real `theta`, `sphharm_theta` runs the three-term recurrence in the degree of the normalised associated Legendre functions, starting from `l = k = Abs[m]`; the result is multiplied by `E^(I m phi)`. For another inexact `theta` it takes the exact value of the angle and lets `N` supply the guard digits. For an exact or symbolic angle it evaluates a template:

`Sqrt[(2 l + 1)/(4 Pi) (l - k)!/(l + k)!] s Sin[theta]^k P(Cos[theta]) E^(I m phi)`

where `P` is the `k`-th derivative of `LegendreP[l, x]`, taken symbolically and then evaluated at `Cos[theta]`. The sign `s` is `(-1)^k` for `m > 0` and 1 otherwise.

**Data structures.** Ordinary expressions. The machine path works in plain doubles.

**Complexity / limits.** The recurrence takes `l - k` steps and is stable. The symbolic form costs the expansion and differentiation of a polynomial of degree `l`, whose terms alternate and grow: summing it in double precision would leave no correct digit at `l = 60`, which is why numbers do not take that path. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/), [Exp](../../elementary-functions/Exp/), [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/)

- NIST DLMF, §14.30 (spherical harmonics).
- Source: [`src/special_functions/sf_extra.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/sf_extra.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`SphericalHarmonicY[l, m, theta, phi]` is the spherical harmonic `Y_l^m`. `theta` is the polar angle from the z axis and `phi` is the azimuth, both in radians. The functions are orthonormal: the integral of `Abs[Y]^2 Sin[theta]` over the sphere is 1. The Condon-Shortley factor `(-1)^m` is included for `m > 0`, so `Y_l^(-m) = (-1)^m Conjugate[Y_l^m]`.

- For integers `l >= 0` and `Abs[m] <= l` the result is an explicit trigonometric expression, also for symbolic angles.
- The value is 0 for `Abs[m] > l`. A negative, symbolic or non-integer `l` stays unevaluated, and so does `l > 200`.
- A machine or arbitrary-precision angle is accurate at every degree up to 200. Substituting a number into the symbolic expression afterwards is not: at a high degree its terms cancel.
- See also: `LegendreP`, `ClebschGordan`.
