# SequencePosition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SequencePosition[list, patt]`**

gives the {start, end} positions of the sublists of list matching the list pattern patt (the matches of SequenceCases).

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [SequenceCases](../../functional-programming/SequenceCases/), [SequenceReplace](../../functional-programming/SequenceReplace/), [MatchQ](../../pattern-matching/MatchQ/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
