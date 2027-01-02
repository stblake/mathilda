# IntersectingQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`IntersectingQ[a, b]`**

gives True if a and b have at least one element in common, and False otherwise.

<details>
<summary>Notes</summary>

Elements are compared with SameQ; the option SameTest -\> f uses f\[x, y\] === True instead. a and b must have the same head.

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

A common element

```mathematica
In[1]:= IntersectingQ[{1, 2, 3}, {3, 4}]
Out[1]= True
```

None in common

```mathematica
In[2]:= IntersectingQ[{1, 2}, {3, 4}]
Out[2]= False
```

A custom test

```mathematica
In[3]:= IntersectingQ[{1, 2}, {2.0}, SameTest -> Equal]
Out[3]= True
```

The default test is SameQ

```mathematica
In[4]:= IntersectingQ[{1, 2}, {2.0}]
Out[4]= False
```

Any head, as long as both are the same

```mathematica
In[5]:= IntersectingQ[f[a, b], f[b, c]]
Out[5]= True
```

Packed integer lists intersect on the machine words

```mathematica
In[6]:= IntersectingQ[Range[10^6], {-1, 10^6}]
Out[6]= True
```

## Implementation notes

**Algorithm.** `builtin_intersectingq` reads an optional `SameTest` rule. Without a test, two int64 buffers (packed or typed LinkedList) go to `setop_packed`/`setop_ll_typed` and the answer is whether the intersection is non-empty. Otherwise both arguments are opened with `setops_open` (which also checks the heads agree, else `IntersectingQ::heads`); the default test fills an `LLIdxSet` hash set from `b` and probes each element of `a`, stopping at the first hit, and a custom test compares all pairs via `setops_test`.

**Data structures.** An `LLIdxSet` hash set over the second argument's elements; machine paths work on the raw buffers.

**Complexity / limits.** O(|a| + |b|) expected with the default test, O(|a| x |b|) test calls with a custom one.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/), [SameQ](../../comparisons/SameQ/), [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/)

- Source: [`src/list/setops.c`](https://github.com/stblake/mathilda/blob/main/src/list/setops.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)
- Tests: [`tests/test_setpredicates.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setpredicates.c)

## Notes & additional examples

### Notes

- `IntersectingQ[a, b]` is `True` when `a` and `b` share an element; `SameTest -> f` changes the comparison.
- Both arguments must be non-atomic with the same head; different heads give `IntersectingQ::heads` and the call stays unevaluated.
- The default test hashes `b` and probes each element of `a`; a custom test compares all pairs. Packed int64 buffers are intersected directly.
- Attributes: `Protected`.
