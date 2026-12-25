# InverseLaplaceTransform

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InverseLaplaceTransform[F, s, t]`**

gives the inverse Laplace transform f(t) of F(s): rational F by residues; a table of standard pairs (s^-nu, Log\[s\]/s, E^(-k Sqrt\[s\]) forms, 1/Sqrt\[s^2 + a^2\], 1/(Sqrt\[s\] + a), E^(-a/s)/s^(nu+1), ...) reached through shifts F(s - a), scalings F(c s), delays E^(-c s) and geometric series of delays (periodic F/(1 -+ E^(-T s)), written with Floor), differentiation and integration in s and convolution products. Other F stay unevaluated.

**`InverseLaplaceTransform[F, {s1, s2, ...}, {t1, t2, ...}]`**

gives the multivariate inverse transform. A list F is threaded over; the option Assumptions is honoured.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [$Assumptions](../../simplification/$Assumptions/), [ConditionalExpression](../../control-flow/ConditionalExpression/), [D](../../calculus/D/), [Sum](../../calculus/Sum/), [Floor](../../arithmetic/Floor/), [ComplexExpand](../../arithmetic/ComplexExpand/), [Cancel](../../algebra/Cancel/), [BesselI](../../special-functions/BesselI/)

- Source: [`src/calculus/transforms_extra.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/transforms_extra.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
