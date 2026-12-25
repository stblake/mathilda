# IntegerReverse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntegerReverse[n]`**

gives the integer whose decimal digits are those of n reversed.

**`IntegerReverse[n, b]`**

reverses the base-b digits.

**`IntegerReverse[n, b, len]`**

reverses the last len base-b digits of n, zero-padded on the left, i.e. FromDigits\[Reverse\[IntegerDigits\[n, b, len\]\], b\]. The sign of n is kept. Listable.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Listable`, `Protected`.

## References

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/number-theory.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/number-theory.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
