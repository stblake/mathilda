# CarlsonRF

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CarlsonRF[x, y, z]`**

Carlson's elliptic integral of the first kind, R\_F(x, y, z) = 1/2 Integrate\[1/Sqrt\[(t + x)(t + y)(t + z)\], {t, 0, Infinity}\]. Symmetric in x, y, z; CarlsonRF\[0, 1 - m, 1\] = EllipticK\[m\].

## Examples

_No verified examples yet for this function._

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

**Attributes:** `Listable`, `NumericFunction`, `Orderless`, `Protected`.

## References

**See also:** [Orderless](../../expression-information/Orderless/)

- Source: [`src/special_functions/carlsonrf.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/carlsonrf.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_jacobizeta_carlsonrf.c`](https://github.com/stblake/mathilda/blob/main/tests/test_jacobizeta_carlsonrf.c)
