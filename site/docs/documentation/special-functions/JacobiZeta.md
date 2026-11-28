# JacobiZeta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`JacobiZeta[phi, m]`**

Jacobi's zeta function Z(phi | m) = EllipticE\[phi, m\] - EllipticE\[m\] EllipticF\[phi, m\] / EllipticK\[m\], parameter m = k^2.

## Examples

_No verified examples yet for this function._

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

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

**See also:** [E](../../mathematical-constants/E/)

- Source: [`src/special_functions/jacobizeta.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/jacobizeta.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_jacobizeta_carlsonrf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobizeta_carlsonrf.c)
