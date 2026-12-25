# InverseFourierTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseFourierTransform[F, w, t]`**

gives Sqrt\[|b|/(2 Pi)^(1 + a)\] Integrate\[F E^(-I b w t), {w, -Infinity, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}).

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [FourierTransform](../../calculus/FourierTransform/), [FourierSinTransform](../../calculus/FourierSinTransform/), [FourierCosTransform](../../calculus/FourierCosTransform/), [InverseFourierSinTransform](../../calculus/InverseFourierSinTransform/), [InverseFourierCosTransform](../../calculus/InverseFourierCosTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/calculus/transforms_extra.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/transforms_extra.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
