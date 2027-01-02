# SequencePosition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SequencePosition[list, patt]`**

gives the {start, end} positions of the sublists of list matching the list pattern patt (the matches of SequenceCases).

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

First and last index of each place where the sublist occurs

```mathematica
In[1]:= SequencePosition[{a, b, c, a, b}, {a, b}]
Out[1]= {{1, 2}, {4, 5}}
```

A pattern: runs of at least two equal elements

```mathematica
In[2]:= SequencePosition[{5, 1, 1, 1, 2, 2}, {x_, x_ ..}]
Out[2]= {{2, 4}, {5, 6}}
```

A match is skipped before the search goes on

```mathematica
In[3]:= SequencePosition[{a, a, a}, {a, a}]
Out[3]= {{1, 2}}
```

```mathematica
In[4]:= SequencePosition[{a, a, a}, {a, a}, Overlaps -> True]
Out[4]= {{1, 2}, {2, 3}}
```

At most one match

```mathematica
In[5]:= SequencePosition[{a, b, c, a, b}, {a, b}, 1]
Out[5]= {{1, 2}}
```

The places where the values fall

```mathematica
In[6]:= SequencePosition[{3, 5, 4, 6, 2}, {x_, y_} /; x > y, Overlaps -> True]
Out[6]= {{2, 3}, {4, 5}}
```

A pair of indices can be used in Take

```mathematica
In[7]:= list = {7, 8, 9, 1, 2}; Map[Take[list, #] &, SequencePosition[list, {x_, y_, z_} /; x < y < z]]
Out[7]= {{7, 8, 9}}
```

```mathematica
In[8]:= SequencePosition[{1, 2, 3}, {4}]
Out[8]= {}

In[9]:= SequencePosition[Characters["GATTACA"], {"T", "T"}]
Out[9]= {{3, 4}}
```

The same question for a string

```mathematica
In[10]:= StringPosition["GATTACA", "TT"]
Out[10]= {{3, 4}}
```

```mathematica
In[11]:= Attributes[SequencePosition]
Out[11]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_sequenceposition` takes a list and a pattern for a sublist; a rule is not accepted here. `fu_seq_args` reads an optional maximum number of matches and the setting of `Overlaps`. Then `fu_seq_scan`, which `SequenceCases` uses as well, runs through the start positions from left to right. At each start it builds the sublists from the longest to the shortest of length 1 and asks `MatchQ` whether the pattern fits. The first hit is recorded with its first and last index. The scan goes on after the match, or at the next element with `Overlaps -> True`. The recorded pairs are returned as a list of two-element lists.

**Data structures.** An array of index pairs that grows with the number of matches.

**Complexity / limits.** For n elements there can be n(n+1)/2 calls of `MatchQ`, each on a new sublist. That is also the case for a literal sublist, for which no faster search is used. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [SequenceCases](../../functional-programming/SequenceCases/), [SequenceReplace](../../functional-programming/SequenceReplace/), [MatchQ](../../pattern-matching/MatchQ/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Options

| option | default | meaning |
|---|---|---|
| `Overlaps` | `False` | `False` continues after the end of a match. `True` continues with the element after the start of the match, so matches may overlap; there is still at most one match for each start. |

### Notes

- `SequencePosition[list, patt]` gives a list of pairs `{first, last}`. Each pair can be used in `Take` or as a span in `Part`.
- The search goes from left to right and tries the longest sublist first at each start. Empty sublists are not tested.
- `Position` looks for single elements, also in deeper levels.
- Attributes: `Protected`.
