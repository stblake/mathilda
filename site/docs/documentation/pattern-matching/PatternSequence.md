# PatternSequence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PatternSequence[p1, p2, ...]`**

is a pattern object that matches a sequence of arguments, each in turn matching p1, p2, ....

**`PatternSequence[]`**

matches an empty (zero-length) sequence of arguments.

<details>
<summary>Notes</summary>

x:PatternSequence\[...\] binds x to the matched sequence.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The patterns are put in place one after the other

```mathematica
In[1]:= MatchQ[f[1, 2, 3], f[PatternSequence[1, 2], 3]]
Out[1]= True
```

A name for several arguments together

```mathematica
In[2]:= Replace[{a, b, c, d}, {x : PatternSequence[_, _], y___} :> {{x}, {y}}]
Out[2]= {{a, b}, {c, d}}
```

```mathematica
In[3]:= Cases[{g[1, 2], g[1, 3], g[2, 1]}, g[PatternSequence[1, _]]]
Out[3]= {g[1, 2], g[1, 3]}
```

Repeating a group of elements

```mathematica
In[4]:= MatchQ[{1, 0, 1, 0}, {PatternSequence[1, 0] ..}]
Out[4]= True
```

One argument or two

```mathematica
In[5]:= Cases[{h[1], h[a, b], h[1, 2]}, h[_Integer | PatternSequence[_Symbol, _Symbol]]]
Out[5]= {h[1], h[a, b]}
```

Names inside and outside

```mathematica
In[6]:= Replace[{1, 2, 3}, {x : PatternSequence[y_, _], _} :> {y, {x}}]
Out[6]= {1, {1, 2}}
```

The empty sequence of patterns matches no argument

```mathematica
In[7]:= MatchQ[f[], f[PatternSequence[]]]
Out[7]= True
```

The order counts; see OrderlessPatternSequence

```mathematica
In[8]:= MatchQ[f[2, 1], f[PatternSequence[1, 2]]]
Out[8]= False
```

```mathematica
In[9]:= Attributes[PatternSequence]
Out[9]= {Protected}
```

## Implementation notes

**What it is.** `PatternSequence[p1, ..., pm]` is a pattern object without a C handler. It matches neighbouring arguments that match p1 to pm in this order. Outside a pattern it stays inert, unlike `Sequence`, which is spliced into every call.

**What reads it.** The matcher treats two cases in `match.c`. Without a name, `match_args_internal` puts the patterns p1 to pm into the argument list in place of the object and continues with the longer list, so `f[PatternSequence[1, 2], 3]` is matched like `f[1, 2, 3]`, and `PatternSequence[]` disappears. With a name, as in `x : PatternSequence[...]`, the patterns cannot simply be spliced, because x has to get all the arguments they use. Then `mai_first_seq` and `mai_named_seq` match the patterns against the arguments and bind x to a `Sequence` of those used.

Inside `..` and `|` the object makes the repeated or chosen part several arguments wide.

**Limits.** With sequence patterns such as `__` inside, the possible divisions of the arguments are tried one after the other, as for `__` itself. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_pattern_matching.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_pattern_matching.c)
- Tests: [`tests/test_parse.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parse.c)
- Tests: [`tests/test_repeated.c`](https://github.com/stblake/mathilda/blob/main/tests/test_repeated.c)

## Notes & additional examples

### Notes

- `PatternSequence[p1, p2, ...]` matches a sequence of neighbouring arguments that match the patterns in this order.
- Without a name, `..` or `|` around it, it is the same as writing the patterns directly.
- A name given to it stands for a sequence. Write `{x}` to get a list.
- It has a meaning only in a pattern; elsewhere it stays as it is. `Sequence` is the corresponding object in ordinary expressions.
- Attributes: `Protected`.
