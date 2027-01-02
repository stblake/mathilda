# BlankSequence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

\_\_ or BlankSequence\[\] represents a sequence of one or more expressions.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

One or more arguments

```mathematica
In[1]:= {MatchQ[f[1, 2], f[__]], MatchQ[f[], f[__]]}
Out[1]= {True, False}
```

With a head: every one of them must have it

```mathematica
In[2]:= MatchQ[{1, 2, a}, {__Integer}]
Out[2]= False
```

The name stands for all the arguments; without an argument the definition does not apply

```mathematica
In[3]:= total[x__] := Plus[x]; {total[1, 2, 3], total[]}
Out[3]= {6, total[]}
```

The sequence is inserted without braces

```mathematica
In[4]:= Replace[{1, 2, 3, 4}, {first_, mid__, last_} :> {last, mid, first}]
Out[4]= {4, 2, 3, 1}
```

All the ways to divide a list into two parts

```mathematica
In[5]:= ReplaceList[{a, b, c}, {x__, y__} :> {{x}, {y}}]
Out[5]= {{{a}, {b, c}}, {{a, b}, {c}}}
```

One replacement takes the first of them: the shortest x

```mathematica
In[6]:= {a, b, c} /. {x__, y__} :> {{x}, {y}}
Out[6]= {{a}, {b, c}}
```

```mathematica
In[7]:= {a, b, c} /. {Longest[x__], y__} :> {{x}, {y}}
Out[7]= {{a, b}, {c}}

In[8]:= Cases[{f[1], f[1, 2], f[]}, f[x__] :> Length[{x}]]
Out[8]= {1, 2}
```

In string patterns: one or more characters

```mathematica
In[9]:= StringCases["ab12cd", x__ ~~ "1" :> x]
Out[9]= {"ab"}
```

A test is applied to each element

```mathematica
In[10]:= MatchQ[{2, 4, 6}, {__?EvenQ}]
Out[10]= True
```

```mathematica
In[11]:= FullForm[x__h]
Out[11]= Pattern[x, BlankSequence[h]]

In[12]:= Attributes[BlankSequence]
Out[12]= {Protected}
```

## Implementation notes

**What it is.** `BlankSequence` is a pattern object without a C handler. The parser turns `__` into `BlankSequence[]`, `__h` into `BlankSequence[h]`, and `x__` into a `Pattern` with this body. It matches a run of one or more arguments.

**What reads it.** `is_sequence_blank` in `match.c` reports the smallest length, 1, and the head. `match_args_internal` then tries the possible lengths of the run, the shortest first, up to the number of arguments that the other patterns leave over. For each length it checks the head of every element in the run, binds the name to a `Sequence` of the elements, and matches the rest. When the rest fails it goes back and lengthens the run. `Longest` reverses the order of the lengths.

**Limits.** A pattern with k sequences can need a number of attempts that grows like the k-th power of the number of arguments. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_eval.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

- `__` is `BlankSequence[]` and `__h` is `BlankSequence[h]`. It matches one or more neighbouring arguments or list elements.
- `x__` stands for a sequence. Write `{x}` to get a list, and `Length[{x}]` for the number of elements.
- If several divisions are possible, the shortest one for the first sequence is tried first. `Longest` changes that.
- `___` also matches no argument at all.
- Attributes: `Protected`.
