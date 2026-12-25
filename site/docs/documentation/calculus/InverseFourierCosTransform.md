# InverseFourierCosTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseFourierCosTransform[F, w, t]`**

gives Sqrt\[|b|/(2 Pi)^(1 + a)\] 2 Integrate\[F Cos\[b w t\], {w, 0, Infinity}\] with FourierParameters -\> {a, b} (default {0, 1}).

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [FourierTransform](../../calculus/FourierTransform/), [InverseFourierTransform](../../calculus/InverseFourierTransform/), [FourierSinTransform](../../calculus/FourierSinTransform/), [FourierCosTransform](../../calculus/FourierCosTransform/), [InverseFourierSinTransform](../../calculus/InverseFourierSinTransform/), [I](../../mathematical-constants/I/), [Sin](../../elementary-functions/Sin/), [Cos](../../elementary-functions/Cos/)

- Source: [`src/calculus/transforms_extra.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/transforms_extra.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
