# KeyTake

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeyTake[assoc, {k1, ...}]`**

Gives the association of only the specified keys, in the requested order.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= KeyTake[<|"a" -> 1, "b" -> 2, "c" -> 3|>, {"c", "a"}]
Out[1]= <|"c" -> 3, "a" -> 1|>

In[2]:= KeyTake[{<|"a" -> 1, "b" -> 2|>, <|"a" -> 3, "b" -> 4|>}, {"a"}]
Out[2]= {<|"a" -> 1|>, <|"a" -> 3|>}
```

### Applications (10)

Keep only a and c

```mathematica
In[3]:= KeyTake[<|a -> 1, b -> 2, c -> 3|>, {a, c}]
Out[3]= <|a -> 1, c -> 3|>
```

In the order asked for

```mathematica
In[4]:= KeyTake[<|a -> 1, b -> 2, c -> 3|>, {c, a}]
Out[4]= <|c -> 3, a -> 1|>
```

A single key

```mathematica
In[5]:= KeyTake[<|a -> 1, b -> 2, c -> 3|>, b]
Out[5]= <|b -> 2|>
```

A key that is not there is skipped

```mathematica
In[6]:= KeyTake[<|a -> 1, b -> 2|>, {a, z}]
Out[6]= <|a -> 1|>
```

A list of records: choose columns

```mathematica
In[7]:= KeyTake[{<|"id" -> 1, "name" -> "x"|>, <|"id" -> 2, "name" -> "y"|>}, "id"]
Out[7]= {<|"id" -> 1|>, <|"id" -> 2|>}
```

The operator form

```mathematica
In[8]:= KeyTake[{a}][<|a -> 1, b -> 2|>]
Out[8]= <|a -> 1|>
```

A key that is a list needs another list around it

```mathematica
In[9]:= KeyTake[<|{1, 2} -> x, 3 -> y|>, {{1, 2}}]
Out[9]= <|{1, 2} -> x|>
```

The complement

```mathematica
In[10]:= KeyDrop[<|a -> 1, b -> 2, c -> 3|>, {a, c}]
Out[10]= <|b -> 2|>
```

Lookup gives values, with a default

```mathematica
In[11]:= Lookup[<|a -> 1, b -> 2|>, {b, z}, 0]
Out[11]= {2, 0}
```

```mathematica
In[12]:= KeyTake[<|a -> 1|>, {}]
Out[12]= <||>
```

## Implementation notes

**Algorithm.** `builtin_keytake` and `KeyDrop` share the routine `assoc_key_select`, with a flag that says which is meant. The second argument is read as one key, or as a list of keys.

To take keys, two hash indexes are built: one over the requested keys, which also records where each occurs last, and one over the keys of the association. The requested keys are then visited in order, and the entry of each one that exists is copied to the result. This is why the result follows the order of the request. A repeated key is used only at its last occurrence. The entry is copied as a whole, so a delayed rule stays delayed.

If the first argument is a list of associations, the same is done for each of them.

**Data structures.** Two open-addressing hash tables (`KeyIndex`) that live during the call, and an array of entries for the new association. Values are shared with the original by reference count.

**Complexity / limits.** Linear: one probe for each entry and each requested key. Building the index over the association costs time in proportion to its length even if only one key is wanted; to read one value use `Lookup` or `assoc[key]`. A first argument that is not an association or a list of them leaves the call unevaluated. Attribute: `Protected`.

- Matches the reference: absent keys are skipped, and a key requested more
  than once is placed at its last occurrence (`{"c", "a", "c"}` gives
  `<|"a" -> .., "c" -> ..|>`).
- `O(n + m)`: the association's entries are hash-indexed once; `RuleDelayed`
  entries stay delayed.

**Attributes:** `Protected`.

## References

**See also:** [RuleDelayed](../../assignment-and-rules/RuleDelayed/)

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)

## Notes & additional examples

### Notes

- The entries of the result stand in the order of the list of keys, not in the order of the association. A key that is listed twice appears once, at its last place in the list.
- Keys that are not in the association are ignored without a message.
- For a list of associations the same keys are taken from each.
- See also `KeyDrop`, `KeySelect`, `Lookup`, `Take`.
