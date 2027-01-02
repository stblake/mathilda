# KeyUnion

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeyUnion[{assoc1, assoc2, ...}]`**

Gives the list of associations padded to the union of all their keys; a key absent from an association is filled with Missing\["KeyAbsent", key\].

**`KeyUnion[{assoc1, assoc2, ...}, f]`**

Fills each absent key k with f\[k\] instead.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= KeyUnion[{<|"a" -> 1|>, <|"b" -> 2|>}, 0 &]
Out[1]= {<|"a" -> 1, "b" -> 0|>, <|"a" -> 0, "b" -> 2|>}
```

### Applications (9)

Pad both to keys a, b, c

```mathematica
In[2]:= KeyUnion[{<|a -> 1, b -> 2|>, <|b -> 3, c -> 4|>}]
Out[2]= {<|a -> 1, b -> 2, c -> Missing["KeyAbsent", c]|>, <|a -> Missing["KeyAbsent", a], b -> 3, c -> 4|>}
```

Fill the gaps with 0

```mathematica
In[3]:= KeyUnion[{<|a -> 1|>, <|b -> 2|>}, 0 &]
Out[3]= {<|a -> 1, b -> 0|>, <|a -> 0, b -> 2|>}
```

The function is given the key

```mathematica
In[4]:= KeyUnion[{<|a -> 1|>, <|b -> 2|>}, f]
Out[4]= {<|a -> 1, b -> f[b]|>, <|a -> f[a], b -> 2|>}
```

Rules and lists of rules will do

```mathematica
In[5]:= KeyUnion[{{a -> 1}, b -> 2}, 0 &]
Out[5]= {<|a -> 1, b -> 0|>, <|a -> 0, b -> 2|>}
```

Brings the keys into the same order

```mathematica
In[6]:= KeyUnion[{<|b -> 1, a -> 2|>, <|a -> 3, b -> 4|>}]
Out[6]= {<|b -> 1, a -> 2|>, <|b -> 4, a -> 3|>}
```

```mathematica
In[7]:= rows = {<|"x" -> 1, "y" -> 2|>, <|"y" -> 5, "z" -> 6|>};
```

A rectangular table from uneven records

```mathematica
In[8]:= Map[Values, KeyUnion[rows, "-" &]]
Out[8]= {{1, 2, "-"}, {"-", 5, 6}}
```

Add records with different keys

```mathematica
In[9]:= Total[KeyUnion[{<|a -> 1, b -> 2|>, <|b -> 3, c -> 4|>}, 0 &]]
Out[9]= <|a -> 1, b -> 5, c -> 4|>
```

```mathematica
In[10]:= KeyUnion[{}]
Out[10]= {}
```

## Implementation notes

**Algorithm.** `builtin_keyunion` equalises a list of associations to a common key
set so they can be processed row-wise. First it collects the union of all keys in
first-appearance order with one hash pass over every entry. Then each association is
rebuilt against a hash index of *its own* keys: for each union key present it copies
the stored value, and for one absent it fills `Missing["KeyAbsent", key]`. The result
is the list of equalised associations. The `assoc_ops_init` wrapper (`ops_keyunion`)
adds the rule/rule-list element forms and `KeyUnion[{…}, f]`, which fills an absent
key `k` with `f[k]` instead.

**Data structures.** A union `KeyIndex` over all distinct keys (keys borrowed), and a
fresh per-association `KeyIndex` so each union key is resolved in one probe rather
than by a membership scan.

**Complexity / limits.** O(total entries) for the union, then O(m · u) probes for `m`
associations and `u` union keys — linear rather than the O(keys · entries) of
repeated scans.

**Attributes:** `Protected`.

## References

**See also:** [RuleDelayed](../../assignment-and-rules/RuleDelayed/), [Missing](../../data-structures/Missing/)

- T. H. Cormen, C. E. Leiserson, R. L. Rivest and C. Stein, *Introduction to Algorithms*, 3rd ed. (MIT Press, 2009), ch. 11 (open-addressing hash tables).
- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)

## Notes & additional examples

### Notes

Every returned association carries the same keys, in first-appearance order across
the inputs, so the list is ready for tabular / row-wise processing. A key missing
from a given association is filled with `Missing["KeyAbsent", key]`; the two-argument
`KeyUnion[{…}, f]` fills it with `f[key]` instead.
