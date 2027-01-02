# KeySortBy

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeySortBy[assoc, f]`**

Sorts an association by f applied to each key (stable).

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= KeySortBy[<|"bbb" -> 1, "a" -> 2, "cc" -> 3|>, StringLength]
Out[1]= <|"a" -> 2, "cc" -> 3, "bbb" -> 1|>
```

### Applications (9)

Order keys by length

```mathematica
In[2]:= KeySortBy[<|"bbb" -> 1, "a" -> 2, "cc" -> 3|>, StringLength]
Out[2]= <|"a" -> 2, "cc" -> 3, "bbb" -> 1|>
```

```mathematica
In[3]:= KeySortBy[<|-3 -> a, 1 -> b, 2 -> c|>, Abs]
Out[3]= <|1 -> b, 2 -> c, -3 -> a|>
```

Largest key first

```mathematica
In[4]:= KeySortBy[<|1 -> a, 2 -> b, 3 -> c|>, Minus]
Out[4]= <|3 -> c, 2 -> b, 1 -> a|>
```

By the second entry of each key

```mathematica
In[5]:= KeySortBy[<|{1, 9} -> a, {2, 3} -> b, {0, 5} -> c|>, Last]
Out[5]= <|{2, 3} -> b, {0, 5} -> c, {1, 9} -> a|>
```

Equal lengths keep their order

```mathematica
In[6]:= KeySortBy[<|"bb" -> 1, "a" -> 2, "cc" -> 3|>, StringLength]
Out[6]= <|"a" -> 2, "bb" -> 1, "cc" -> 3|>
```

The operator form

```mathematica
In[7]:= KeySortBy[StringLength][<|"bb" -> 1, "a" -> 2|>]
Out[7]= <|"a" -> 2, "bb" -> 1|>
```

An order of your own

```mathematica
In[8]:= KeySortBy[<|"mar" -> 3, "jan" -> 1, "feb" -> 2|>, First[FirstPosition[{"jan", "feb", "mar"}, #]] &]
Out[8]= <|"jan" -> 1, "feb" -> 2, "mar" -> 3|>
```

```mathematica
In[9]:= KeySortBy[<|b -> 1, a -> 2|>, Identity] === KeySort[<|b -> 1, a -> 2|>]
Out[9]= True

In[10]:= KeySortBy[<||>, f]
Out[10]= <||>
```

## Implementation notes

**Algorithm.** `builtin_keysortby` computes `f[key]` once per entry, storing the
owned `f`-values in a parallel array, then runs a **stable insertion sort** keyed by
those values (compared with `expr_compare`). Stability is deliberate: entries whose
`f`-values tie keep their association order. The entries are rebuilt into a fresh
`Association` in the sorted order.

**Data structures.** Two parallel `Expr**` arrays — the entry copies and their
`f`-values — reordered together by the insertion sort.

**Complexity / limits.** O(n²) comparisons in the worst case (insertion sort, chosen
for a cheap stable order) with one `f` evaluation per entry, which is well suited to
the modest sizes associations usually reach. `KeySort` sorts by the keys themselves;
`SortBy` is the list/association analogue that sorts by a function of the values.

**Attributes:** `Protected`.

## References

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

### Notes

Entries are ordered by `f` applied to each key, with ties keeping the association's
original order (the sort is stable). `f` is evaluated once per key. Contrast
`KeySort` (sort by the keys directly) and `SortBy` (sort by a function of the
values).
