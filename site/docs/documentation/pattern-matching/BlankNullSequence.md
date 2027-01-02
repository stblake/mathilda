# BlankNullSequence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

\_\_\_ or BlankNullSequence\[\] represents a sequence of zero or more expressions.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

Any number of arguments, also none

```mathematica
In[1]:= {MatchQ[f[], f[___]], MatchQ[f[1, 2], f[___]]}
Out[1]= {True, True}
```

The difference from the double blank

```mathematica
In[2]:= {MatchQ[{}, {___}], MatchQ[{}, {__}]}
Out[2]= {True, False}
```

Cutting a list at an element

```mathematica
In[3]:= {1, 5, x, 2, 7} /. {a___, x, b___} :> {{a}, {b}}
Out[3]= {{1, 5}, {2, 7}}
```

Optional further arguments

```mathematica
In[4]:= opt[x_, rest___] := {x, {rest}}; {opt[1], opt[1, 2, 3]}
Out[4]= {{1, {}}, {1, {2, 3}}}
```

Somewhere two neighbours are in falling order

```mathematica
In[5]:= MatchQ[{3, 5, 4}, {___, x_, y_, ___} /; x > y]
Out[5]= True
```

The parts may be empty

```mathematica
In[6]:= ReplaceList[{a, b}, {x___, y___} :> {{x}, {y}}]
Out[6]= {{{}, {a, b}}, {{a}, {b}}, {{a, b}, {}}}
```

Removing repeated elements

```mathematica
In[7]:= {3, 1, 3, 2, 1} //. {u___, v_, w___, v_, z___} :> {u, v, w, z}
Out[7]= {3, 1, 2}
```

With a head: the condition holds trivially for no argument

```mathematica
In[8]:= Cases[{g[], g[1], g[1, a]}, g[___Integer]]
Out[8]= {g[], g[1]}
```

```mathematica
In[9]:= MemberQ[{{1, 2}, {5, 0}, {0, 3}}, {___, 0, ___}]
Out[9]= True
```

In string patterns: any number of characters

```mathematica
In[10]:= StringReplace["f(x) = 1 [old]", " [" ~~ ___ ~~ "]" -> ""]
Out[10]= "f(x) = 1"
```

```mathematica
In[11]:= FullForm[x___]
Out[11]= Pattern[x, BlankNullSequence[]]

In[12]:= Attributes[BlankNullSequence]
Out[12]= {Protected}
```

## Implementation notes

**What it is.** `BlankNullSequence` is a pattern object without a C handler. The parser turns `___` into `BlankNullSequence[]`, `___h` into `BlankNullSequence[h]`, and `x___` into a `Pattern` with this body. It matches a run of any number of arguments, also an empty one.

**What reads it.** `is_sequence_blank` in `match.c` reports the smallest length, 0, and the head; that length is the only difference from `BlankSequence`. `match_args_internal` tries the possible lengths of the run, the shortest first. For each length it checks the head of every element, binds the name to a `Sequence` of the elements, which is `Sequence[]` for an empty run, and matches the rest. When the rest fails it goes back and lengthens the run.

**Limits.** A pattern such as `{___, x_, ___, x_, ___}` tries all positions, so the cost grows with a power of the number of arguments. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_backtrack.c`](https://github.com/stblake/mathilda/blob/main/tests/test_backtrack.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)

## Notes & additional examples

### Notes

- `___` is `BlankNullSequence[]` and `___h` is `BlankNullSequence[h]`. It matches any number of neighbouring arguments or list elements, including none.
- If `x___` matches nothing, `x` is an empty sequence: `f[x]` becomes `f[]` and `{x}` becomes `{}`.
- If several divisions are possible, the shortest one for the first sequence is tried first. `Longest` changes that.
- Attributes: `Protected`.
