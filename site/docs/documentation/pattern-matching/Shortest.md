# Shortest

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Shortest[p]`**

is a pattern object that matches the shortest sequence consistent with the pattern p.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The text up to the next closing bracket

```mathematica
In[1]:= StringCases["<a><b>", "<" ~~ Shortest[x__] ~~ ">" :> x]
Out[1]= {"a", "b"}
```

Without it the match in a string is as long as possible

```mathematica
In[2]:= StringCases["<a><b>", "<" ~~ x__ ~~ ">" :> x]
Out[2]= {"a><b"}
```

Removing comments one by one

```mathematica
In[3]:= StringReplace["a /*x*/ b /*y*/ c", "/*" ~~ Shortest[___] ~~ "*/" -> ""]
Out[3]= "a  b  c"
```

In lists short sequences are tried first anyway

```mathematica
In[4]:= {a, b, c} /. {Shortest[x__], y__} :> {{x}, {y}}
Out[4]= {{a}, {b, c}}
```

```mathematica
In[5]:= {a, b, c} /. {Longest[x__], y__} :> {{x}, {y}}
Out[5]= {{a, b}, {c}}
```

All matches, the shortest x first

```mathematica
In[6]:= ReplaceList[{a, b, c}, {Shortest[x__], y__} :> {{x}, {y}}]
Out[6]= {{{a}, {b, c}}, {{a, b}, {c}}}
```

Two wishes: the one with the higher priority is met first

```mathematica
In[7]:= {a, b, c, d} /. {Shortest[x__, 1], Shortest[y__, 2]} :> {{x}, {y}}
Out[7]= {{a, b, c}, {d}}
```

Cutting at the first zero

```mathematica
In[8]:= {1, 2, 0, 3, 0, 4} /. {Shortest[x___], 0, y___} :> {{x}, {y}}
Out[8]= {{1, 2}, {3, 0, 4}}
```

```mathematica
In[9]:= Attributes[Shortest]
Out[9]= {Protected}
```

## Implementation notes

**What it is.** `Shortest[p]` is a pattern wrapper without a C handler. It asks the matcher to try the possible lengths of a sequence from the smallest to the largest.

**What reads it.** `match_args_internal` in `match.c` removes the wrappers `Longest`, `Shortest`, `Pattern` and `Optional` from the next pattern and remembers which of them it found. Short sequences are tried first in any case, so for `__`, `___` and `..` in lists the wrapper states the default. For an `Optional` pattern it has an effect: the default value is tried before the argument. With a priority as the second argument `match_args_priority` chooses the lengths for the pattern with the highest priority first; that is done for ordinary heads, and not for heads that are `Flat` or `Orderless`.

The string functions translate the wrapper for their own pattern engine. There long matches are the default, and the wrapper changes the result.

**Limits.** The number of attempts in the worst case is the same as without the wrapper. Attributes: `Protected`.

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

- `Shortest[p]` asks for the shortest sequence that allows the whole pattern to match. It decides which match is found first and does not change which matches exist.
- `Shortest[p, priority]` orders several such requests in one pattern; the largest number is served first.
- It is used mostly in string patterns, where long matches are the default. In a list pattern it has an effect only together with a priority, or inside `Longest`.
- Attributes: `Protected`.
