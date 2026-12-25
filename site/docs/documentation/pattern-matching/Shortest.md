# Shortest

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Shortest[p]`**

is a pattern object that matches the shortest sequence consistent with the pattern p.

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

```mathematica
In[1]:= {a, b, c} /. {Shortest[x__], y__} :> {{x}, {y}}
Out[1]= {{a}, {b, c}}

In[2]:= {a, b, c} /. {Longest[x__], y__} :> {{x}, {y}}
Out[2]= {{a, b}, {c}}

In[3]:= ReplaceList[{a, b, c}, {Shortest[x__], y__} :> {{x}, {y}}]
Out[3]= {{{a}, {b, c}}, {{a, b}, {c}}}

In[4]:= ReplaceList[{a, b, c}, {Longest[x__], y__} :> {{x}, {y}}]
Out[4]= {{{a, b}, {c}}, {{a}, {b, c}}}
```

## Implementation notes

`Shortest[p]` is a pattern-matching modifier resolved inside the argument matcher in `src/match.c`, with no builtin. When peeling a leading pattern, the matcher unwraps wrapper heads (`Pattern`, `Optional`, `Longest`, `Shortest`) and sets an `is_shortest` flag (a following `Longest` overrides it). The flag biases the backtracking sequence matcher to prefer the *fewest* arguments consistent with the rest of the pattern (e.g. for `Optional`+`Shortest` it tries the absent/default binding first), inverting the default greedy ("longest") preference. It does not change which matches are *possible*, only the order they are tried.

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_pattern_matching.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_pattern_matching.c)
- Tests: [`tests/test_match_descriptor.c`](https://github.com/stblake/mathilda/blob/main/tests/test_match_descriptor.c)
- Tests: [`tests/test_match_extensive.c`](https://github.com/stblake/mathilda/blob/main/tests/test_match_extensive.c)

## Notes & additional examples

### Notes

`Shortest[p]` forces a sequence pattern to consume as few elements as possible, so the shortest partition is tried first (Out[1]). It is the dual of `Longest` (Out[2]).
