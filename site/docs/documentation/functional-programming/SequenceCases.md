# SequenceCases

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SequenceCases[list, patt]`**

gives the contiguous sublists of list matching the list pattern patt, left to right, longest first at each position, non-overlapping.

**`SequenceCases[list, patt -> rhs]`**

gives rhs for each match. SequenceCases\[list, patt, n\] gives at most n. Option Overlaps -\> True starts a match at every position.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [SequencePosition](../../functional-programming/SequencePosition/), [SequenceReplace](../../functional-programming/SequenceReplace/), [MatchQ](../../pattern-matching/MatchQ/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
