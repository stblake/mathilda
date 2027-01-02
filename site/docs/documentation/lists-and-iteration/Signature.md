# Signature

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Signature[list]`**

gives the signature of the permutation needed to put the elements of list into canonical order: 1 if it is even, -1 if it is odd, and 0 if two elements are equal.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Even and odd permutations

```mathematica
In[1]:= {Signature[{1, 2, 3}], Signature[{2, 1, 3}]}
Out[1]= {1, -1}
```

Symbols are compared in canonical order

```mathematica
In[2]:= Signature[{a, c, b}]
Out[2]= -1
```

A repeated element gives 0

```mathematica
In[3]:= Signature[{1, 2, 1}]
Out[3]= 0
```

The signs of all of S3

```mathematica
In[4]:= Table[Signature[p], {p, Permutations[{1, 2, 3}]}]
Out[4]= {1, -1, -1, 1, 1, -1}
```

Any head is accepted

```mathematica
In[5]:= Signature[f[b, a]]
Out[5]= -1
```

The reversal of 10^5 elements is even; O(n log n)

```mathematica
In[6]:= Signature[Range[10^5, 1, -1]]
Out[6]= 1
```

## Implementation notes

**Algorithm.** `builtin_signature` sorts an index array with `qsort` using `sig_cmp` (canonical `expr_compare` order, ties broken by position; an int64 LinkedList is gathered to raw words first). If any adjacent pair compares equal the answer is `0`; otherwise it counts the cycles of the sorting permutation with a `seen` map, and the sign is `(-1)^(n - cycles)`. A packed or `NDArray` vector goes to `ndred_signature` in `ndreduce.c`, which computes the same thing on the buffer.

**Data structures.** A `size_t` permutation array and a byte `seen` array; comparisons read the elements in place.

**Complexity / limits.** O(n log n) comparisons. An atom gives `Signature::normal`; lists of length 0 or 1 give `1`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [Compile](../../control-flow/Compile/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_audit_lists_and_iteration.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_lists_and_iteration.c)
- Tests: [`tests/test_det_expand_simplify_eqs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_det_expand_simplify_eqs.c)
- Tests: [`tests/test_setpredicates.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setpredicates.c)

## Notes & additional examples

### Notes

- `Signature[list]` is the sign of the permutation that sorts `list` into canonical order: `1` for even, `-1` for odd, `0` when two elements are equal.
- Any head is accepted; an atom gives `Signature::normal`. The sort is O(n log n), and the parity is read from the cycle count.
- A packed or `NDArray` vector is answered on its buffer (`ndred_signature`), with the same result as the boxed path.
- Attributes: `Protected`.
