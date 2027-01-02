# KeyValueMap

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeyValueMap[f, assoc]`**

Gives {f\[k1, v1\], f\[k2, v2\], ...}.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= KeyValueMap[f, <|a -> 1, b -> 2|>]
Out[1]= {f[a, 1], f[b, 2]}

In[2]:= KeyValueMap[Plus, <|1 -> 10, 2 -> 20|>]
Out[2]= {11, 22}
```

### Applications (10)

F sees each key and value

```mathematica
In[3]:= KeyValueMap[f, <|a -> 1, b -> 2|>]
Out[3]= {f[a, 1], f[b, 2]}
```

Rebuild rules from key and value

```mathematica
In[4]:= KeyValueMap[#1 -> #2^2 &, <|a -> 2, b -> 3|>]
Out[4]= {a -> 4, b -> 9}
```

Pairs

```mathematica
In[5]:= KeyValueMap[List, <|a -> 1, b -> 2|>]
Out[5]= {{a, 1}, {b, 2}}
```

The operator form

```mathematica
In[6]:= KeyValueMap[f][<|a -> 1|>]
Out[6]= {f[a, 1]}
```

Format a line for each entry

```mathematica
In[7]:= KeyValueMap[StringJoin[#1, "=", ToString[#2]] &, <|"x" -> 1, "y" -> 2|>]
Out[7]= {"x=1", "y=2"}
```

Sum of key times value

```mathematica
In[8]:= Total[KeyValueMap[Times, <|2 -> 3, 5 -> 2|>]]
Out[8]= 16
```

A number from its factorisation

```mathematica
In[9]:= Times @@ KeyValueMap[Power, <|2 -> 3, 5 -> 1|>]
Out[9]= 40
```

Exchange keys and values

```mathematica
In[10]:= Association[KeyValueMap[#2 -> #1 &, <|a -> 1, b -> 2|>]]
Out[10]= <|1 -> a, 2 -> b|>
```

Map sees only the value and keeps the association

```mathematica
In[11]:= Map[f, <|a -> 1|>]
Out[11]= <|a -> f[1]|>
```

```mathematica
In[12]:= KeyValueMap[f, <||>]
Out[12]= {}
```

## Implementation notes

**Algorithm.** `builtin_keyvaluemap` builds `List[f[k1, v1], f[k2, v2], …]` — one
`f` applied to the key and value of each entry, in order. The applications are
*not* forced inside the builtin; the enclosing evaluator reduces each `f[ki, vi]` as
usual, so an operator like `#1 -> #2^2 &` produces ordinary rules.

**Data structures.** One `List` of freshly constructed `f[k, v]` nodes; no hash index
(it is a straight ordered walk).

**Complexity / limits.** O(n) to construct, plus whatever the evaluator spends
reducing each application. Unlike `KeyMap` (transforms keys, result is an
association) and `Map` over an association (transforms values), `KeyValueMap` sees
both parts and returns a plain `List`.

**Attributes:** `Protected`.

## References

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)

## Notes & additional examples

### Notes

`f` is applied to each key and value together, and the results form a plain `List`
(not an association). This is the two-argument counterpart of mapping over an
association, which sees only the values.
