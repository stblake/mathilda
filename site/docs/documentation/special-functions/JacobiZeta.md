# JacobiZeta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiZeta[phi, m]`**

Jacobi's zeta function Z(phi | m) = EllipticE\[phi, m\] - EllipticE\[m\] EllipticF\[phi, m\] / EllipticK\[m\], parameter m = k^2.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= JacobiZeta[1., 0.5]
Out[1]= 0.138235
```

The definition

```mathematica
In[2]:= EllipticE[1., 0.5] - EllipticE[0.5] EllipticF[1., 0.5]/EllipticK[0.5]
Out[2]= 0.138235
```

```mathematica
In[3]:= {JacobiZeta[0, m], JacobiZeta[phi, 0]}
Out[3]= {0, 0}

In[4]:= N[JacobiZeta[1, 1/2], 30]
Out[4]= 0.138235396761047067908259710960

In[5]:= JacobiZeta[{0.5, 1., 1.5}, 0.5]
Out[5]= {0.118049, 0.138235, 0.0227725}
```

Periodic, unlike the integrals it is made of

```mathematica
In[6]:= JacobiZeta[1. + Pi, 0.5] - JacobiZeta[1., 0.5] // Chop
Out[6]= 0
```

At m = 1 it is the sine

```mathematica
In[7]:= JacobiZeta[1., 1.]
Out[7]= 0.841471
```

Small m, where the two terms of the definition nearly cancel

```mathematica
In[8]:= {JacobiZeta[1., 1.*^-6], 1.*^-6/4 Sin[2.]}
Out[8]= {2.27324*^-7, 2.27324*^-7}
```

```mathematica
In[9]:= FindMaximum[JacobiZeta[x, 0.5], {x, 0.7}]
Out[9]= {0.146993, {x -> 0.828505}}

In[10]:= JacobiZeta[1. + 0.5 I, 0.5]
Out[10]= 0.221035 - 0.0519752*I
```

Symbolic arguments stay

```mathematica
In[11]:= JacobiZeta[phi, m]
Out[11]= JacobiZeta[phi, m]
```

## Algorithm

Mathilda -- JacobiZeta[phi, m], Jacobi's zeta function

```text
    Z(phi | m) = E(phi | m) - E(m) F(phi | m) / K(m),

in the PARAMETER convention m = k^2 of the Legendre forms (elliptic.h).  Z is
```

odd and pi-periodic in phi, and vanishes at phi = 0, at m = 0, and at phi = Pi/2 for m < 1.

```text
Exact values: JacobiZeta[0, m] = JacobiZeta[phi, 0] = 0.  Everything else
```

exact stays symbolic.

```text
Numerics.  One machine helper, sf_machine_jacobi_zeta, serves the scalar
```

builtin, the packed / NDArray binary kernel and Compile[] (src/ndkernels.c),

```text
so the surfaces agree bit for bit.  The defining difference cancels: near
```

phi = 0 both terms are ~phi and Z ~ phi (1 - E/K) ~ phi m / 2, so for a

```text
small m the difference keeps log2(2/m) bits fewer.  For 0 < m <= 1/2 the
```

helper therefore sums Jacobi's nome series (DLMF 22.16.32 with 22.2.2),

```text
    Z = (2 Pi / K) Sum_{n>=1} q^n / (1 - q^(2n)) Sin(2 n v),
    q = exp(-Pi K(1 - m) / K(m)) <= e^-Pi,   v = Pi F(phi | m) / (2 K(m)),
```

which has no cancellation (q from its series in lambda, below); for 1/2 < m < 1 (E/K < 0.73: at most a factor 3.7) and m < 0 the difference itself, declining when its two terms cancel by more than 4x; m = 1 is

```text
Sin(phi) for |phi| <= Pi/2.  The elliptic pieces
are the machine Carlson kernels the Legendre forms use.  A decline, a
```

complex argument or m > 1 takes arb on the precision ladder (E, K, F and E(phi|m) in ball arithmetic, which absorbs the cancellation).

Attributes: Listable, NumericFunction, Protected.

## Implementation notes

**Algorithm.** `builtin_jacobizeta` sends real machine arguments to `sf_machine_jacobi_zeta`, which chooses by the parameter:

- `phi = 0` or `m = 0` gives 0, and `m = 1` with `|phi| <= Pi/2` gives `sin(phi)`.
- `0 < m <= 1/2`: a Fourier series in the nome `q`, `(2 Pi/K) Sum[q^n/(1 - q^(2n)) Sin[2 n v]]` with `v = Pi F/(2K)`. The nome comes from its own series in `m`. Nothing cancels, so a very small `m` is handled with full accuracy.
- `1/2 < m < 1` and `m < 0`: the defining difference, with the machine kernels for `E`, `F` and `K`. The helper declines when the two terms cancel by more than a factor of 4.

A declined call, `m > 1`, complex arguments and arbitrary precision go to `flint_num_jacobi_zeta`, which evaluates the definition in ball arithmetic and raises the working precision until the digits are certain.

The exact rules are only `Z(0 | m) = Z(phi | 0) = 0`.

**Data structures.** Doubles; Arb balls on the other path. Packed lists, `NDArray`s and `Compile[]` use the machine helper.

**Complexity / limits.** A few terms of the series, or four elliptic integrals. There is no derivative rule. Attributes: `Listable`, `NumericFunction`, `Protected`.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [Listable](../../expression-information/Listable/), [NumericFunction](../../expression-information/NumericFunction/), [Protected](../../expression-information/Protected/), [E](../../mathematical-constants/E/)

- NIST DLMF, §22.16(iii) (Jacobi's zeta function).
- Source: [`src/special_functions/jacobizeta.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobizeta.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_flint_bridge.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_bridge.c)
- Tests: [`tests/test_jacobizeta_carlsonrf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobizeta_carlsonrf.c)

## Notes & additional examples

### Notes

`JacobiZeta[phi, m]` is Jacobi's zeta function `Z(phi | m) = E(phi | m) - E(m) F(phi | m)/K(m)`. It is the part of the incomplete integral of the second kind that is left after the steady growth is taken off.

- The first argument is the **amplitude** `phi`, not `u = EllipticF[phi, m]`. Some books write `Z(u)`; that is `JacobiZeta[JacobiAmplitude[u, m], m]`.
- The second argument is the **parameter** `m = k^2`, not the modulus `k`.
- It is odd in `phi` and has period `Pi`. For `m < 1` it vanishes at every multiple of `Pi/2`; at machine precision a rounding-size number can appear there.
- `D` and `Integrate` do not evaluate it.
- See also: `EllipticE`, `EllipticF`, `EllipticK`.
