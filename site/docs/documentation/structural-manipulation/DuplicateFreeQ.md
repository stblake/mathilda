# DuplicateFreeQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DuplicateFreeQ[list]`**

gives True if no two elements of list are the same (SameQ), and False otherwise.

**`DuplicateFreeQ[list, test]`**

treats x and y as the same when test\[x, y\] gives True.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The basic test

```mathematica
In[1]:= {DuplicateFreeQ[{1, 2, 3}], DuplicateFreeQ[{1, 2, 1}]}
Out[1]= {True, False}
```

The default test is SameQ, so 1 and 1.0 differ

```mathematica
In[2]:= DuplicateFreeQ[{1, 1.0}]
Out[2]= True
```

A custom test

```mathematica
In[3]:= DuplicateFreeQ[{1, 1.0}, Equal]
Out[3]= False
```

Any pairwise test: 1 and 2 are close

```mathematica
In[4]:= DuplicateFreeQ[{1, 2, 4}, Abs[#1 - #2] < 2 &]
Out[4]= False
```

Any head is accepted

```mathematica
In[5]:= DuplicateFreeQ[f[a, b, a]]
Out[5]= False
```

A packed integer list is decided on its buffer

```mathematica
In[6]:= DuplicateFreeQ[Range[10^6]]
Out[6]= True
```

## Implementation notes

**Algorithm.** `builtin_duplicatefreeq` with the default test: a packed int64 `NDArray` is deduplicated on its buffer (`setop_packed_delete_duplicates`) and compared by length; a typed LinkedList likewise via `dedup_ll_machine`; anything else is opened as a sequence (`llq_open`) and inserted into an `LLIdxSet` hash set, stopping at the first element already present. With a test it compares every pair with `same_test_equal`.

**Data structures.** An index hash set (`LLIdxSet`) over element positions, keyed by `expr_hash` of the peeked elements; machine buffers use the integer set operations.

**Complexity / limits.** O(n) expected with the default test, O(n^2) test calls with a custom one.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [SameQ](../../comparisons/SameQ/), [False](../../control-flow/False/), [Protected](../../expression-information/Protected/), [Compile](../../control-flow/Compile/)

- Source: [`src/list/setops.c`](https://github.com/stblake/mathilda/blob/main/src/list/setops.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_flint_polymat.c`](https://github.com/stblake/mathilda/blob/main/tests/test_flint_polymat.c)
- Tests: [`tests/test_implicit3d.c`](https://github.com/stblake/mathilda/blob/main/tests/test_implicit3d.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)
- Tests: [`tests/test_nsolve_bnp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_nsolve_bnp.c)

## Notes & additional examples

### Notes

- `DuplicateFreeQ[list]` is `True` when no two elements are `SameQ`; `DuplicateFreeQ[list, test]` uses `test[x, y] === True` instead.
- Any head is accepted; an atom gives `DuplicateFreeQ::normal`.
- The default test is one hash pass that stops at the first repeat; a custom test compares all pairs (O(n^2)). Packed and LinkedList integer data are deduplicated on the machine words.
- Attributes: `Protected`.
