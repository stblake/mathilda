# CarmichaelLambda

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CarmichaelLambda[n]`**

gives Carmichael's function lambda(n): the smallest m with a^m == 1 (mod n) for every a coprime to n. CarmichaelLambda\[-n\] = CarmichaelLambda\[n\]; CarmichaelLambda\[0\] is 0. Listable.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [LCM](../../number-theory/LCM/), [NDArray](../../linear-algebra/NDArray/), [FactorInteger](../../number-theory/FactorInteger/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
