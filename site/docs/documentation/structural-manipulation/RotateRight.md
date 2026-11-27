# RotateRight

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RotateRight[expr, n]`**

Rotates the elements of expr n positions to the right.

**`RotateRight[expr]`**

Rotates one position to the right.

**`RotateRight[expr, {n1, n2, ...}]`**

Rotates successive levels of expr by n1, n2, ....

## Examples (1)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (1)

```mathematica
In[1]:= RotateRight[{1,2,3,4},1]
Out[1]= {4, 1, 2, 3}
```

## Implementation notes

**Algorithm.** `builtin_rotateright` cyclically shifts elements toward the back by `n` (default
1). It negates the shift spec (an integer or a per-level `List` of integers) and delegates to
the same `rotate_rec` worker used by `RotateLeft`, so the offset wrapping and per-level nested
behaviour are identical with the opposite sign.

**Attributes:** `Protected`.

## References

**See also:** [RotateLeft](../../structural-manipulation/RotateLeft/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)

## Notes & additional examples

### Notes

Cyclically shifts elements `n` positions to the right; it is the inverse of `RotateLeft`.
