# SequenceCases

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SequenceCases[list, patt]`**

gives the contiguous sublists of list matching the list pattern patt, left to right, longest first at each position, non-overlapping.

**`SequenceCases[list, patt -> rhs]`**

gives rhs for each match. SequenceCases\[list, patt, n\] gives at most n. Option Overlaps -\> True starts a match at every position.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

The sublists of neighbours that match

```mathematica
In[1]:= SequenceCases[{1, 2, 3, 1, 5}, {x_, y_} /; x < y]
Out[1]= {{1, 2}, {1, 5}}
```

At each place the longest match is taken: runs of equal elements

```mathematica
In[2]:= SequenceCases[{1, 1, 2, 2, 2, 3}, {x_ ..}]
Out[2]= {{1, 1}, {2, 2, 2}, {3}}
```

With a rule its right-hand side is collected

```mathematica
In[3]:= SequenceCases[{1, 2, 3, 1, 5}, {x_, y_} /; x < y :> x + y]
Out[3]= {3, 6}
```

A match is skipped before the search goes on

```mathematica
In[4]:= SequenceCases[{1, 2, 3, 4}, {_, _}]
Out[4]= {{1, 2}, {3, 4}}
```

Here the search goes on one element further

```mathematica
In[5]:= SequenceCases[{1, 2, 3, 4}, {_, _}, Overlaps -> True]
Out[5]= {{1, 2}, {2, 3}, {3, 4}}
```

At most one match

```mathematica
In[6]:= SequenceCases[{1, 2, 3, 1, 5}, {x_, y_} /; x < y, 1]
Out[6]= {{1, 2}}
```

The pattern is matched with the sublist as a whole: increasing runs

```mathematica
In[7]:= SequenceCases[{1, 2, 4, 3, 5, 1}, _?OrderedQ]
Out[7]= {{1, 2, 4}, {3, 5}, {1}}
```

A name and the numbers that follow it

```mathematica
In[8]:= SequenceCases[{"x", 3, "y", "z", 5, 7}, {s_String, n__Integer} :> {s, {n}}]
Out[8]= {{"x", {3}}, {"z", {5, 7}}}
```

```mathematica
In[9]:= SequenceCases[{a, b, c}, {d}]
Out[9]= {}

In[10]:= SequenceCases[{}, {_}]
Out[10]= {}
```

Cases looks at single elements

```mathematica
In[11]:= Cases[{1, 2, 3, 1, 5}, x_ /; x > 2]
Out[11]= {3, 5}
```

```mathematica
In[12]:= Attributes[SequenceCases]
Out[12]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_sequencecases` takes a list and a pattern, or a rule whose left-hand side is the pattern. `fu_seq_args` reads an optional maximum number of matches and the setting of `Overlaps`. The search itself is `fu_seq_scan`, which `SequencePosition` uses as well. For each start position, from left to right, it builds the sublists from the longest to the shortest of length 1 and asks `MatchQ` (`fu_seq_match`) whether the pattern fits. The first hit ends the search at this start. The scan goes on after the match, or at the next element with `Overlaps -> True`.

The matching sublist is the result for a pattern. For a rule, `Replace` applies the rule to the sublist, so conditions and delayed right-hand sides work as usual.

**Data structures.** An array of pairs with the first and last index of each match.

**Complexity / limits.** For n elements there can be n(n+1)/2 calls of `MatchQ`, each on a new sublist, because the length of the pattern is not analysed beforehand. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [SequencePosition](../../functional-programming/SequencePosition/), [SequenceReplace](../../functional-programming/SequenceReplace/), [MatchQ](../../pattern-matching/MatchQ/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `Overlaps` | `False` | `False` continues after the end of a match. `True` continues with the element after the start of the match, so matches may overlap; there is still at most one match for each start. |

### Notes

- The pattern must describe a list, for example `{x_, y_}` or `{__Integer}`. It is compared with the contiguous sublists of `list`.
- The search goes from left to right and tries the longest sublist first at each start. Empty sublists are not tested.
- `SequencePosition` gives the places of the matches and `SequenceReplace` replaces them.
- Attributes: `Protected`.
