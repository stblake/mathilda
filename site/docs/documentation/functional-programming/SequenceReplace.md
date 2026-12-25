# SequenceReplace

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SequenceReplace[list, patt -> rhs]`**

replaces each non-overlapping contiguous sublist matching patt by the single element rhs. A list of rules is tried in order at each position; SequenceReplace\[list, rules, n\] replaces at most n sublists.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [SequenceCases](../../functional-programming/SequenceCases/), [SequencePosition](../../functional-programming/SequencePosition/), [MatchQ](../../pattern-matching/MatchQ/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
