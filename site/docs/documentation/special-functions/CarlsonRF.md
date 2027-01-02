# CarlsonRF

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CarlsonRF[x, y, z]`**

Carlson's elliptic integral of the first kind, R\_F(x, y, z) = 1/2 Integrate\[1/Sqrt\[(t + x)(t + y)(t + z)\], {t, 0, Infinity}\]. Symmetric in x, y, z; CarlsonRF\[0, 1 - m, 1\] = EllipticK\[m\].

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

```mathematica
In[1]:= CarlsonRF[1., 2., 3.]
Out[1]= 0.726946
```

The definition

```mathematica
In[2]:= 1/2 NIntegrate[1/Sqrt[(t + 1) (t + 2) (t + 3)], {t, 0, Infinity}]
Out[2]= 0.726946
```

Symmetric, so the arguments are sorted

```mathematica
In[3]:= CarlsonRF[c, a, b]
Out[3]= CarlsonRF[a, b, c]
```

Three equal arguments give 1/Sqrt[x]

```mathematica
In[4]:= CarlsonRF[4, 4, 4]
Out[4]= 1/2
```

```mathematica
In[5]:= N[CarlsonRF[1, 2, 3], 30]
Out[5]= 0.726945935468908198539570626020
```

The complete integral of the first kind

```mathematica
In[6]:= {CarlsonRF[0., 0.7, 1.], EllipticK[0.3]}
Out[6]= {1.71389, 1.71389}
```

The incomplete one

```mathematica
In[7]:= With[{p = 0.8, m = 0.3}, {Sin[p] CarlsonRF[Cos[p]^2, 1 - m Sin[p]^2, 1], EllipticF[p, m]}]
Out[7]= {0.824317, 0.824317}
```

Homogeneous of degree -1/2

```mathematica
In[8]:= {CarlsonRF[2., 4., 6.], CarlsonRF[1., 2., 3.]/Sqrt[2.]}
Out[8]= {0.514028, 0.514028}
```

```mathematica
In[9]:= CarlsonRF[0., 1., {1., 2., 4.}]
Out[9]= {1.5708, 1.31103, 1.07826}

In[10]:= CarlsonRF[1. + I, 2., 3.]
Out[10]= 0.698456 - 0.078304*I
```

Half the perimeter of the lemniscate of unit radius

```mathematica
In[11]:= 2 CarlsonRF[0., 2., 1.]
Out[11]= 2.62206
```

```mathematica
In[12]:= 2 NIntegrate[1/Sqrt[1 - t^4], {t, 0, 1}]
Out[12]= 2.62206
```

## Algorithm

Mathilda -- CarlsonRF[x, y, z], Carlson's elliptic integral of the first kind

```text
    R_F(x, y, z) = 1/2 Int_0^Infinity dt / Sqrt[(t + x)(t + y)(t + z)],
```

symmetric in its three arguments; R_F(0, 1 - m, 1) = EllipticK[m].

```text
Exact values: R_F(x, x, x) = 1/Sqrt[x] for a number x != 0.  Everything else
```

exact stays symbolic.

```text
Numerics.  One machine helper, sf_machine_carlson_rf, serves the scalar
```

builtin, the packed / NDArray n-ary kernel and Compile[] (src/ndkernels.c), so the surfaces agree bit for bit: for real x, y, z >= 0 (at most one zero) the duplication algorithm the Legendre forms already use (elliptic_machine_carlson_rf, src/special_functions/elliptic.c); for a negative or complex argument arb's acb_elliptic_rf at 53 bits, which takes

```text
Carlson's principal branch.  Arbitrary precision: the same arb function on the
```

precision ladder.

Attributes: Listable, NumericFunction, Orderless (R_F is symmetric), Protected.

## Implementation notes

**Algorithm.** `builtin_carlsonrf` sends machine arguments to `sf_machine_carlson_rf`. It sorts the three arguments first, because the rounding of the algorithm depends on their order although the function does not.

- Real arguments `>= 0` with at most one zero use `elliptic_machine_carlson_rf`, Carlson's duplication algorithm. Each step replaces `x`, `y`, `z` by `(x + L)/4` and so on, with `L = sqrt(x y) + sqrt(y z) + sqrt(z x)`, which brings the arguments together; a short series about their mean ends it. `EllipticF` uses the same routine.
- Negative or complex arguments use Arb's `acb_elliptic_rf` at 53 bits.

Arbitrary precision goes to `flint_num_carlson_rf`, the same Arb function at the requested number of digits. The only exact rule is `R_F(x, x, x) = x^(-1/2)` for a nonzero number `x`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` use the same helper.

**Complexity / limits.** The spread of the arguments shrinks by 4 at each step, so a handful of steps is enough. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Orderless`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Orderless`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/)

- B. C. Carlson, *Numerical computation of real or complex elliptic integrals*, Numer. Algorithms 10 (1995) 13-26.
- NIST DLMF, §19.16 (symmetric integrals) and §19.25 (relations to the Legendre forms).
- Source: [`src/special_functions/carlsonrf.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/carlsonrf.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_jacobizeta_carlsonrf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobizeta_carlsonrf.c)

## Notes & additional examples

### Notes

`CarlsonRF[x, y, z]` is Carlson's symmetric elliptic integral of the first kind, `1/2 Integrate[1/Sqrt[(t + x) (t + y) (t + z)], {t, 0, Infinity}]`. The arguments are the three shifts themselves; there is no modulus or parameter. In terms of the parameter `m = k^2`, `EllipticK[m] = CarlsonRF[0, 1 - m, 1]`.

- At most one argument may be zero. With two zeros the integral diverges and the call stays unevaluated.
- For negative or complex arguments the principal branch of the square roots is used.
- Exact calls stay symbolic except when all three arguments are equal. `D` is not evaluated.
- See also: `EllipticF`, `EllipticK`.
