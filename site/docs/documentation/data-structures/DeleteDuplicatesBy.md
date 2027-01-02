# DeleteDuplicatesBy

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DeleteDuplicatesBy[expr, f]`**

Keeps the first element for each distinct f\[element\], preserving order. Over an association, f is applied to the values and the surviving entries are kept (keys preserved).

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= DeleteDuplicatesBy[{1, 12, 3, 14, 5}, EvenQ]
Out[1]= {1, 12}

In[2]:= DeleteDuplicatesBy[<|"a" -> 1, "b" -> 12, "c" -> 3|>, EvenQ]
Out[2]= <|"a" -> 1, "b" -> 12|>
```

### Applications (10)

First odd and first even survive

```mathematica
In[3]:= DeleteDuplicatesBy[{1, 2, 3, 4, 5, 6}, EvenQ]
Out[3]= {1, 2}
```

Keyed by |x|

```mathematica
In[4]:= DeleteDuplicatesBy[{-1, 1, 2, -2, 3}, Abs]
Out[4]= {-1, 2, 3}
```

Ignore upper and lower case

```mathematica
In[5]:= DeleteDuplicatesBy[{"Ann", "bob", "ANN", "Bob"}, ToLowerCase]
Out[5]= {"Ann", "bob"}
```

One row for each value in the first column

```mathematica
In[6]:= DeleteDuplicatesBy[{{1, a}, {2, b}, {1, c}}, First]
Out[6]= {{1, a}, {2, b}}
```

The values of an association are compared

```mathematica
In[7]:= DeleteDuplicatesBy[<|a -> 1, b -> -1, c -> 2|>, Abs]
Out[7]= <|a -> 1, c -> 2|>
```

The operator form

```mathematica
In[8]:= DeleteDuplicatesBy[Abs][{3, -3, 4}]
Out[8]= {3, 4}
```

Pairs without regard to order

```mathematica
In[9]:= DeleteDuplicatesBy[{{1, 2}, {2, 1}, {1, 3}}, Sort]
Out[9]= {{1, 2}, {1, 3}}
```

The smallest number with each count of binary ones

```mathematica
In[10]:= DeleteDuplicatesBy[Range[20], DigitCount[#, 2, 1] &]
Out[10]= {1, 3, 7, 15}
```

Merge nearly equal numbers

```mathematica
In[11]:= DeleteDuplicatesBy[{1.01, 1.02, 2.5, 2.49}, Round[#, 0.5] &]
Out[11]= {1.01, 2.5}
```

```mathematica
In[12]:= DeleteDuplicatesBy[{a, b, a}, Identity] === DeleteDuplicates[{a, b, a}]
Out[12]= True
```

## Implementation notes

**Algorithm.** `builtin_deleteduplicatesby` walks through the elements once. For each it evaluates `f[element]` and tries to add the result to a hash set. If the value is new, the position of the element is recorded as kept; if it is already there, the element is dropped. At the end the kept elements are collected in their original order. Values are compared as `SameQ` does, so `1` and `1.` count as different.

For an association `f` is applied to the values, and the result is an association with the surviving entries. The head of any other expression is kept, so the function also works on `g[...]`.

**Data structures.** `LLIdxSet`, an open-addressing hash set of positions, which looks the values up in an array of all the results of `f`. An array of the kept positions. The input is read through `LLSeq`, which covers ordinary expressions, associations and linked lists.

**Complexity / limits.** Linear in the length: one evaluation of `f` and one hash probe for each element. The results of `f` are all held in memory until the end. There is no compiled path, since `f` can return anything. An argument without elements, such as a number, leaves the call unevaluated. With one argument, `DeleteDuplicatesBy[f]` is an operator that can be applied to a list. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/list/setops.c`](https://github.com/stblake/mathilda/blob/main/src/list/setops.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)

## Notes & additional examples

### Notes

`DeleteDuplicatesBy[list, f]` keeps the first element for each distinct value of
`f[element]`, preserving order — the deduplicating cousin of `GatherBy`, returning
one representative per group instead of the groups themselves. With
`f = Abs` it collapses `±x` to whichever sign appears first. Over an association
`f` is applied to each value and the surviving entries are returned as an
association with keys preserved. Use `DeleteDuplicates` for the plain
`f = Identity` case.
