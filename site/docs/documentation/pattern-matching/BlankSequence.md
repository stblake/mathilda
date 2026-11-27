# BlankSequence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

\_\_ or BlankSequence\[\] represents a sequence of one or more expressions.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

```mathematica
In[1]:= MatchQ[f[1, 2], f[__]]
Out[1]= True

In[2]:= MatchQ[f[], f[__]]
Out[2]= False

In[3]:= FullForm[__]
Out[3]= BlankSequence[]
```

## Implementation notes

`BlankSequence` is a pattern object head, not an evaluator builtin: `__` parses to `BlankSequence[]` and `__h` to `BlankSequence[h]` (and `x__` to `Pattern[x, BlankSequence[...]]`). It matches a sequence of **one or more** consecutive arguments. The matcher recognises it in `src/match.c` via `is_sequence_blank`, which sets `min_len = 1` and reports the optional head constraint. Sequence matching against an argument list is handled by `match_args_internal`, which backtracks over the possible partitions of the argument run; an optional head `h` requires every element of the matched run to have head `h` (same atomic-type-to-head mapping as `Blank`). Contrast `BlankNullSequence` (`min_len = 0`).

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

`__` (`BlankSequence[]`) matches a sequence of *one or more* expressions, so it fails on the empty argument list (Out[2]). For zero-or-more use `BlankNullSequence` (`___`).
