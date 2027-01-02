# OrderlessPatternSequence

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`OrderlessPatternSequence[p1, p2, ...]`**

is a pattern object that matches a sequence of arguments, in any order, that together match p1, p2, ....

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The arguments may come in any order

```mathematica
In[1]:= Cases[{f[1, 2], f[2, 1], f[3, 4]}, f[OrderlessPatternSequence[1, 2]]]
Out[1]= {f[1, 2], f[2, 1]}
```

```mathematica
In[2]:= MatchQ[f[1, 2, 3], f[OrderlessPatternSequence[3, 1, 2]]]
Out[2]= True
```

Each name gets the argument that fits

```mathematica
In[3]:= Replace[f["x", 5], f[OrderlessPatternSequence[n_Integer, s_String]] :> {n, s}]
Out[3]= {5, "x"}
```

One definition for both orders

```mathematica
In[4]:= scale[OrderlessPatternSequence[v_List, k_?NumberQ]] := k v; {scale[3, {1, 2}], scale[{1, 2}, 3]}
Out[4]= {{3, 6}, {3, 6}}
```

Only the part in the middle is free

```mathematica
In[5]:= MatchQ[f[0, 2, 1, 9], f[0, OrderlessPatternSequence[1, 2], 9]]
Out[5]= True
```

Testing that a list contains 1 and 2

```mathematica
In[6]:= MatchQ[{5, 1, 7, 2}, {OrderlessPatternSequence[1, 2, ___]}]
Out[6]= True
```

The other elements

```mathematica
In[7]:= Replace[{5, 1, 7}, {OrderlessPatternSequence[1, r___]} :> {r}]
Out[7]= {5, 7}
```

Every pattern needs an argument of its own

```mathematica
In[8]:= MatchQ[f[1, 1], f[OrderlessPatternSequence[1, 2]]]
Out[8]= False
```

PatternSequence keeps the order

```mathematica
In[9]:= MatchQ[f[2, 1], f[PatternSequence[1, 2]]]
Out[9]= False
```

```mathematica
In[10]:= Attributes[OrderlessPatternSequence]
Out[10]= {Protected}
```

## Implementation notes

**What it is.** `OrderlessPatternSequence[p1, ..., pm]` is a pattern object without a C handler. It matches a run of arguments that, in some order, match p1 to pm.

**What reads it.** When `match_args_internal` in `match.c` meets it, it determines how many arguments the patterns can take together and tries runs of these lengths, starting at the current argument. For each run `ops_assign` looks for an assignment of arguments to patterns: it takes the patterns in turn, gives each one an argument, or several for a sequence pattern, that has not been used, and goes back when a later pattern finds none. When all arguments of the run are used, the match continues with the patterns behind the object. If that fails, the next assignment is tried. A name given to the whole object is bound to the arguments in their original order.

**Limits.** For m patterns there can be m! assignments, so the cost grows very fast when the patterns are general, as with several blanks. Literal patterns fail early and are cheap. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Condition](../../pattern-matching/Condition/)

- Source: [`src/match.c`](https://github.com/stblake/mathilda/blob/main/src/match.c)
- Specification: [`docs/spec/builtins/pattern-matching.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/pattern-matching.md)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_pattern_matching.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_pattern_matching.c)

## Notes & additional examples

### Notes

- `OrderlessPatternSequence[p1, p2, ...]` matches a sequence of arguments that matches the patterns in some order.
- The arguments themselves are not rearranged. To make a function ignore the order of its arguments in general, give it the attribute `Orderless`.
- `x : OrderlessPatternSequence[...]` names the whole sequence, in the order in which the arguments stand.
- The number of orders grows quickly with the number of patterns; the construct is meant for a few.
- Attributes: `Protected`.
