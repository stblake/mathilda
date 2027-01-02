# Insert

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Insert[expr, elem, n]`**

inserts elem at position n in expr (negative n counts from the end).

**`Insert[expr, elem, {i, j, ...}]`**

inserts at the position {i, j, ...} inside expr.

**`Insert[expr, elem, {{i1, ...}, {i2, ...}, ...}]`**

inserts at several positions, each naming a place in the original expr.

<details>
<summary>Notes</summary>

On a LinkedList it gives a new LinkedList; a position outside the list gives Insert::ins.

</details>

## Examples (17)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= Catenate[{<|"a" -> 1|>, <|"b" -> 2|>}]
Out[1]= {1, 2}

In[2]:= Insert[<|"a" -> 1, "b" -> 2, "c" -> 3|>, "d" -> 4, Key["b"]]
Out[2]= <|"a" -> 1, "d" -> 4, "b" -> 2, "c" -> 3|>

In[3]:= Insert[<|"a" -> 1, "b" -> 2, "c" -> 3|>, "a" -> 9, 3]
Out[3]= <|"b" -> 2, "a" -> 9, "c" -> 3|>

In[4]:= Pick[<|"a" -> 1, "b" -> 2, "c" -> 3|>, {True, False, True}]
Out[4]= <|"a" -> 1, "c" -> 3|>

In[5]:= Partition[<|"a" -> 1, "b" -> 2|>, 1]
Out[5]= Partition[<|"a" -> 1, "b" -> 2|>, 1]

In[6]:= Reverse[<|"x" -> {1, 2}, "y" -> {3, 4}|>, 2]
Out[6]= <|"x" -> {2, 1}, "y" -> {4, 3}|>
```

### Applications (11)

X goes before position 2

```mathematica
In[7]:= Insert[{a, b, c}, x, 2]
Out[7]= {a, x, b, c}
```

-1 appends at the end

```mathematica
In[8]:= Insert[{a, b, c}, x, -1]
Out[8]= {a, b, c, x}
```

Insert at several positions at once

```mathematica
In[9]:= Insert[{a, b, c, d}, x, {{2}, {4}}]
Out[9]= {a, x, b, c, x, d}
```

Inside the second row

```mathematica
In[10]:= Insert[{{1, 2}, {3, 4}}, x, {2, 1}]
Out[10]= {{1, 2}, {x, 3, 4}}
```

Any head

```mathematica
In[11]:= Insert[f[a, b], x, 2]
Out[11]= f[a, x, b]
```

The same position twice

```mathematica
In[12]:= Insert[{a, b, c}, x, {{1}, {1}, {-1}}]
Out[12]= {x, x, a, b, c, x}
```

A rule into an association

```mathematica
In[13]:= Insert[<|a -> 1, b -> 2|>, c -> 3, 1]
Out[13]= <|c -> 3, a -> 1, b -> 2|>
```

Before the entry with key b

```mathematica
In[14]:= Insert[<|a -> 1, b -> 2|>, c -> 3, Key[b]]
Out[14]= <|a -> 1, c -> 3, b -> 2|>
```

The operator form

```mathematica
In[15]:= Insert[x, 2][{a, b}]
Out[15]= {a, x, b}
```

There is no position 5, so it stays as it is, with a message

```mathematica
In[16]:= Quiet[Insert[{a, b}, x, 5]]
Out[16]= Insert[{a, b}, x, 5]
```

Into a sorted list

```mathematica
In[17]:= With[{list = {1, 3, 7, 9}, x = 5}, Insert[list, x, LengthWhile[list, # < x &] + 1]]
Out[17]= {1, 3, 5, 7, 9}
```

## Implementation notes

**Algorithm.** `builtin_insert` checks the position first. It must be an integer, a list of integers (a path into nested parts) or a list of such lists (several positions); anything else gives the message `Insert::psl`. `positions_reachable` then tests that every position exists, and gives a message if not.

`expr_insert` does the insertion. `insert_path` follows a path down, and rebuilds the expressions along it with one argument more at the last level. A negative index counts from the end, with -1 after the last element. For several positions, `normalize_path` first turns the negative indices into positive ones, and the positions are sorted in descending order. Each insertion then leaves the remaining positions valid, so all positions refer to the original expression.

An association has a separate routine, `assoc_insert`. It takes rules, and accepts a key as position. An entry with the same key is removed, so the new one wins.

**Data structures.** New argument arrays along the path; the untouched parts are shared with the original.

**Complexity / limits.** Linear in the length of the expressions along the path, for each position. An atom as first argument gives `Insert::normal`. Attribute: `Protected`.

- `Insert` removes an existing entry with the inserted key, so the new position
  wins; a non-rule element returns the association unchanged, and an
  out-of-range position or absent key leaves the call unevaluated
  (the reference).
- An association used as a `Pick` selector is atomic: the whole expression if
  it matches the pattern, else `Sequence[]`, as in the reference (it no longer
  builds malformed `Rule[]` nodes).

**Attributes:** `Protected`.

## References

**See also:** [Catenate](../../data-structures/Catenate/), [Pick](../../data-structures/Pick/), [Partition](../../data-structures/Partition/)

- Source: [`src/part.c`](https://github.com/stblake/mathilda/blob/main/src/part.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_ds_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ds_ops.c)

## Notes & additional examples

### Notes

`Insert[expr, elem, pos]` inserts `elem` so that it occupies position `pos` in
the result, shifting later elements along; negative positions count from the end,
so `pos = -1` appends. A position may be a path for nested insertion, and a list
of positions `{{p1}, {p2}, ...}` inserts a copy of `elem` at each (positions
refer to the original expression). The original head is preserved, so `Insert`
works on any expression, not just lists.
