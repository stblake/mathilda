# ReverseSortBy

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ReverseSortBy[list, f]`**

Sorts by f in descending order. Over an association, sorts by f of each value, descending.

**`ReverseSortBy[list, f, p]`**

Sorts by f using the reversed ordering function p.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= ReverseSort[{3, 1, 4, 1, 5, 9, 2}]
Out[1]= {9, 5, 4, 3, 2, 1, 1}

In[2]:= ReverseSort[<|"a" -> 3, "b" -> 1, "c" -> 2|>]
Out[2]= <|"a" -> 3, "c" -> 2, "b" -> 1|>
```

### Applications (12)

The longest string first

```mathematica
In[3]:= ReverseSortBy[{"fig", "banana", "kiwi"}, StringLength]
Out[3]= {"banana", "kiwi", "fig"}
```

```mathematica
In[4]:= ReverseSortBy[{{1, x}, {3, y}, {2, z}}, First]
Out[4]= {{3, y}, {2, z}, {1, x}}
```

The most frequent letter first

```mathematica
In[5]:= ReverseSortBy[Tally[Characters["banana"]], Last]
Out[5]= {{"a", 3}, {"n", 2}, {"b", 1}}
```

With a list of functions the second decides when the first gives equal values

```mathematica
In[6]:= ReverseSortBy[{{1, 2}, {2, 1}, {1, 3}}, {First, Last}]
Out[6]= {{2, 1}, {1, 3}, {1, 2}}
```

Equal keys: the elements themselves are compared, in reverse order too

```mathematica
In[7]:= ReverseSortBy[{2, -2, 1, -1}, Abs]
Out[7]= {2, -2, 1, -1}
```

An association is sorted by its values and keeps its keys

```mathematica
In[8]:= ReverseSortBy[<|"a" -> 2, "b" -> 5, "c" -> 3|>, Identity]
Out[8]= <|"b" -> 5, "c" -> 3, "a" -> 2|>
```

An ordering function for the keys, reversed

```mathematica
In[9]:= {ReverseSortBy[{1, 3, 2}, Identity, Less], ReverseSortBy[{1, 3, 2}, Identity, Greater]}
Out[9]= {{3, 2, 1}, {1, 2, 3}}
```

The operator form

```mathematica
In[10]:= ReverseSortBy[Last][{{a, 1}, {b, 3}}]
Out[10]= {{b, 3}, {a, 1}}
```

The three numbers up to 20 with the most divisors

```mathematica
In[11]:= Take[ReverseSortBy[Range[20], DivisorSigma[0, #] &], 3]
Out[11]= {20, 18, 12}
```

Any head will do

```mathematica
In[12]:= ReverseSortBy[h[3, 1, 2], Identity]
Out[12]= h[3, 2, 1]
```

```mathematica
In[13]:= ReverseSortBy[{}, f]
Out[13]= {}

In[14]:= Attributes[ReverseSortBy]
Out[14]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_reverse_sort_by` reduces the work to `SortBy`. For two arguments it builds the corresponding `SortBy` call (`sort_call_as`), runs `builtin_sort_by`, and reverses the elements of the result with `reverse_top_level`. Ties are broken by the canonical order of the elements themselves, so after the reversal equal keys appear in reverse canonical order.

The form with an ordering function p is not a reversal of the finished list. `sort_by_with_p` puts the elements in canonical order first and then merge-sorts them with the test `p[key2, key1]`, that is, with the two arguments of p exchanged. An association is sorted by `f` of each value, and the keys go with their values. With one argument the operator form stays unevaluated until it is applied.

**Data structures.** The keys are computed once per element and stored next to the elements. A packed array is reversed directly in its buffer, one row at a time.

**Complexity / limits.** n evaluations of `f`, O(n log n) comparisons, and a linear reversal. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ReverseSort](../../functional-programming/ReverseSort/), [Sort](../../data-structures/Sort/)

- Source: [`src/sort.c`](https://github.com/stblake/mathilda/blob/main/src/sort.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)

## Notes & additional examples

### Notes

- `ReverseSortBy[list, f]` sorts by the values `f[element]` from the last to the first in canonical order. It is the same as `Reverse[SortBy[list, f]]`.
- `ReverseSortBy[list, f, p]` orders the keys with the function `p`, reversed.
- Keys are compared in canonical order, not by size. For exact numbers and machine numbers the two agree, but `Sqrt[2]` and `3` are ordered as expressions. Use `N[f[#]] &` in such a case.
- An atom as the first argument issues `ReverseSortBy::normal`.
- Attributes: `Protected`.
