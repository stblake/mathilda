# SequenceReplace

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SequenceReplace[list, patt -> rhs]`**

replaces each non-overlapping contiguous sublist matching patt by the single element rhs. A list of rules is tried in order at each position; SequenceReplace\[list, rules, n\] replaces at most n sublists.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Each occurrence of the sublist becomes one element

```mathematica
In[1]:= SequenceReplace[{a, b, c, a, b}, {a, b} -> x]
Out[1]= {x, c, x}
```

An empty sequence removes it

```mathematica
In[2]:= SequenceReplace[{a, b, c, a, b}, {a, b} -> Sequence[]]
Out[2]= {c}
```

A sequence puts in several elements: swapping neighbours

```mathematica
In[3]:= SequenceReplace[{1, 2, 3, 4, 5}, {x_, y_} :> Sequence[y, x]]
Out[3]= {2, 1, 4, 3, 5}
```

Run-length encoding

```mathematica
In[4]:= SequenceReplace[{1, 1, 2, 2, 2, 3}, r : {x_ ..} :> {x, Length[r]}]
Out[4]= {{1, 2}, {2, 3}, {3, 1}}
```

And back

```mathematica
In[5]:= SequenceReplace[{{1, 2}, {2, 3}, {3, 1}}, {{x_, n_}} :> Sequence @@ Table[x, n]]
Out[5]= {1, 1, 2, 2, 2, 3}
```

At most one replacement

```mathematica
In[6]:= SequenceReplace[{a, b, c, a, b}, {a, b} -> x, 1]
Out[6]= {x, c, a, b}
```

With several rules the first that fits at a place is used

```mathematica
In[7]:= SequenceReplace[{a, b, c}, {{a, b} -> 1, {b, c} -> 2}]
Out[7]= {1, c}
```

One step of evaluating a formula

```mathematica
In[8]:= SequenceReplace[{3, "+", 4, "*", 5}, {x_, "*", y_} :> x y]
Out[8]= {3, "+", 20}
```

Turning brackets into nested lists, from the inside out

```mathematica
In[9]:= FixedPoint[SequenceReplace[#, {"(", x___, ")"} /; FreeQ[{x}, "(" | ")"] :> {x}] &, {"(", 1, "(", 2, 3, ")", ")"}]
Out[9]= {{1, {2, 3}}}
```

```mathematica
In[10]:= SequenceReplace[{1, 2, 3}, {5} -> 0]
Out[10]= {1, 2, 3}
```

ReplaceAll with sequence patterns makes one replacement only

```mathematica
In[11]:= {a, b, c, a, b} /. {u___, a, b, v___} :> {u, x, v}
Out[11]= {x, c, a, b}
```

```mathematica
In[12]:= Attributes[SequenceReplace]
Out[12]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_sequencereplace` takes a list, a rule or a list of rules, and optionally the largest number of replacements. It walks through the list from left to right. At each position it tries the rules in the order given, and for each rule the sublists that start there, from the longest to the shortest of length 1. Whether one fits is decided by `MatchQ`. At the first hit `Replace` applies the rule to the sublist, the result is appended to the output as one element, and the walk continues behind the sublist. If no rule fits, the element itself is appended and the walk moves on by one.

The output is returned as a list and evaluated as usual; that is when a `Sequence` is spliced in.

**Data structures.** An output array with at most as many entries as the input.

**Complexity / limits.** For n elements and r rules there can be about r n^2/2 calls of `MatchQ`, each on a new sublist. Matches never overlap, and the option `Overlaps` of the related functions does not exist here. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [SequenceCases](../../functional-programming/SequenceCases/), [SequencePosition](../../functional-programming/SequencePosition/), [MatchQ](../../pattern-matching/MatchQ/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `SequenceReplace[list, rule]` and `SequenceReplace[list, {rule1, ...}]` replace contiguous sublists. The left-hand sides must describe lists. A third argument `n` limits the number of replacements.
- The replacement is put in as one element. Use `Sequence` to put in several or none.
- The list is scanned once from left to right. At each start the rules are tried in order, each with the longest sublist first. Replaced elements are not looked at again.
- Attributes: `Protected`.
