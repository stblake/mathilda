# PositionIndex

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PositionIndex[list]`**

Gives \<|value -\> {positions}|\> mapping each distinct element to the list of 1-based positions where it occurs. O(n).

**`PositionIndex[assoc]`**

Gives \<|value -\> {keys}|\>, the keys at which each value occurs.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= PositionIndex[{a, b, a, c, a, b}]
Out[1]= <|a -> {1, 3, 5}, b -> {2, 6}, c -> {4}|>

In[2]:= PositionIndex[<|"a" -> x, "b" -> y, "c" -> x|>]
Out[2]= <|x -> {"a", "c"}, y -> {"b"}|>
```

### Applications (9)

Each value -> the positions it occurs at

```mathematica
In[3]:= PositionIndex[{a, b, a, c, b, a}]
Out[3]= <|a -> {1, 3, 6}, b -> {2, 5}, c -> {4}|>
```

Look up the positions of one value

```mathematica
In[4]:= PositionIndex[{a, b, a}][a]
Out[4]= {1, 3}
```

For an association: the keys that hold each value

```mathematica
In[5]:= PositionIndex[<|x -> 1, y -> 2, z -> 1|>]
Out[5]= <|1 -> {x, z}, 2 -> {y}|>
```

```mathematica
In[6]:= PositionIndex[Characters["banana"]]
Out[6]= <|"b" -> {1}, "a" -> {2, 4, 6}, "n" -> {3, 5}|>
```

The repeated elements and where they are

```mathematica
In[7]:= Select[PositionIndex[{3, 1, 4, 1, 5, 9, 3}], Length[#] > 1 &]
Out[7]= <|3 -> {1, 7}, 1 -> {2, 4}|>
```

```mathematica
In[8]:= Map[Length, PositionIndex[{a, b, a}]] === Counts[{a, b, a}]
Out[8]= True
```

The period of a sequence shows in the positions

```mathematica
In[9]:= PositionIndex[Mod[2^Range[8], 7]]
Out[9]= <|2 -> {1, 4, 7}, 4 -> {2, 5, 8}, 1 -> {3, 6}|>
```

Exact and approximate numbers are different

```mathematica
In[10]:= PositionIndex[{1, 1.}]
Out[10]= <|1 -> {1}, 1.0 -> {2}|>
```

```mathematica
In[11]:= PositionIndex[{}]
Out[11]= <||>
```

## Implementation notes

**Algorithm.** `builtin_positionindex` groups the elements with `group_indices`, the routine that also serves grouping functions. It gives every distinct element a group number with the help of a hash table, and then lays the positions out group by group in one array. From that the function builds one rule `element -> {positions}` for each group, in the order in which the elements first appear.

`ops_positionindex`, a wrapper installed in `src/assoc_ops.c`, adds the form for an association: each distinct value is mapped to the list of keys that hold it.

**Data structures.** An open-addressing hash table over the distinct elements, and arrays with the order, start and size of the groups. Positions are ordinary integers counted from 1.

**Complexity / limits.** Linear in the length of the list. Elements are the same when they are structurally equal, as with `SameQ`; `1` and `1.` get separate entries. Only the top level is indexed: in a list of lists the sublists are the elements. An argument that is not a list or an association leaves the call unevaluated. `Position` is the better choice for a single value or for a pattern. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)

## Notes & additional examples

### Notes

The result maps each distinct element to the sorted list of 1-based positions where
it appears, in first-appearance order of the values. It is the inverse view of a list
and runs in one O(n) hash pass. `PositionIndex[assoc]` instead maps each distinct
value to the list of keys that hold it.
