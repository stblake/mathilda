# CatalanNumber

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CatalanNumber[n]`**

gives the nth Catalan number Binomial\[2n, n\]/(n + 1). Other numbers use the continuation 4^n Gamma\[n + 1/2\]/(Sqrt\[Pi\] Gamma\[n + 2\]); CatalanNumber\[-1\] is -1/2 and it is 0 at the other negative integers. Listable, NumericFunction.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
