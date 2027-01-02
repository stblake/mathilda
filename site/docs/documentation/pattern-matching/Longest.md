# Longest

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Longest[p]`**

is a pattern object that matches the longest sequence consistent with the pattern p.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Normally the first sequence is made as short as possible

```mathematica
In[1]:= {a, b, c} /. {x__, y__} :> {{x}, {y}}
Out[1]= {{a}, {b, c}}
```

With Longest as long as possible

```mathematica
In[2]:= {a, b, c} /. {Longest[x__], y__} :> {{x}, {y}}
Out[2]= {{a, b}, {c}}
```

The same matches exist, in another order

```mathematica
In[3]:= ReplaceList[{a, b, c}, {Longest[x__], y__} :> {{x}, {y}}]
Out[3]= {{{a, b}, {c}}, {{a}, {b, c}}}
```

The whole run is taken

```mathematica
In[4]:= Replace[{a, a, a, b}, {Longest[a ..], rest___} :> {"run", rest}]
Out[4]= {"run", b}
```

And without it only one element

```mathematica
In[5]:= Replace[{a, a, a, b}, {a .., rest___} :> {"run", rest}]
Out[5]= {"run", a, a, b}
```

All the integers at the beginning

```mathematica
In[6]:= Replace[{1, 2, 3, x, 4}, {Longest[n___Integer], rest___} :> {{n}, {rest}}]
Out[6]= {{1, 2, 3}, {x, 4}}
```

In strings the long match is already the default

```mathematica
In[7]:= StringCases["<a><b>", "<" ~~ x__ ~~ ">" :> x]
Out[7]= {"a><b"}
```

```mathematica
In[8]:= StringCases["<a><b>", "<" ~~ Shortest[x__] ~~ ">" :> x]
Out[8]= {"a", "b"}
```

Two wishes: the one with the higher priority is met first

```mathematica
In[9]:= {a, b, c, d} /. {Longest[x__, 1], Longest[y__, 2]} :> {{x}, {y}}
Out[9]= {{a}, {b, c, d}}
```

```mathematica
In[10]:= Attributes[Longest]
Out[10]= {Protected}
```

## Implementation notes

**What it is.** `Longest[p]` is a pattern wrapper without a C handler. It changes the order in which the matcher tries the possible lengths of a sequence.

**What reads it.** `match_args_internal` in `match.c` removes the wrappers `Longest`, `Shortest`, `Pattern` and `Optional` from the next pattern and remembers which of them it found. For a pattern that can take between a smallest and a largest number of arguments it normally tries the smallest number first; with `Longest` it starts from the largest and goes down. Each attempt is followed by the match of the remaining patterns, so the first success is the longest one that allows the rest to match.

With a priority as the second argument `match_args_priority` chooses the lengths for the pattern with the highest priority first. That is done for ordinary heads, and not for heads that are `Flat` or `Orderless`.

The string functions translate the wrapper for their own pattern engine.

**Limits.** The number of attempts in the worst case is the same as without the wrapper. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Shortest](../../pattern-matching/Shortest/), [Orderless](../../expression-information/Orderless/), [Flat](../../expression-information/Flat/)

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_pattern_matching.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_pattern_matching.c)
- Tests: [`tests/test_match_extensive.c`](https://github.com/stblake/mathilda/blob/main/tests/test_match_extensive.c)
- Tests: [`tests/test_repeated.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repeated.c)
- Tests: [`tests/test_replace.c`](https://github.com/stblake/mathilda/blob/main/tests/test_replace.c)

## Notes & additional examples

### Notes

- `Longest[p]` asks for the longest sequence that allows the whole pattern to match. It decides which match is found first and does not change which matches exist.
- `Longest[p, priority]` orders several such requests in one pattern; the largest number is served first.
- In list patterns short sequences are tried first, so `Longest` has an effect there. In string patterns long matches are the default, and `Shortest` is the one that changes something.
- Attributes: `Protected`.
