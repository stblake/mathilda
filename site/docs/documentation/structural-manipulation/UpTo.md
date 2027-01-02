# UpTo

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`UpTo[n]`**

is a symbolic specification that represents up to n objects or positions. If n objects or positions are available, all are used. If fewer are available, only those available are used.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Two elements are available, so two are taken

```mathematica
In[1]:= Take[{a, b, c, d}, UpTo[2]]
Out[1]= {a, b}
```

Fewer than five are available, so all are taken

```mathematica
In[2]:= Take[{a, b}, UpTo[5]]
Out[2]= {a, b}
```

In each dimension of a matrix

```mathematica
In[3]:= Take[{{1, 2, 3}, {4, 5, 6}}, UpTo[5], UpTo[2]]
Out[3]= {{1, 2}, {4, 5}}
```

The last block may be shorter; Partition with 2 would drop e

```mathematica
In[4]:= Partition[{a, b, c, d, e}, UpTo[2]]
Out[4]= {{a, b}, {c, d}, {e}}
```

As the end of a span

```mathematica
In[5]:= {a, b, c}[[1 ;; UpTo[5]]]
Out[5]= {a, b, c}
```

Characters of a string

```mathematica
In[6]:= StringTake["abc", UpTo[5]]
Out[6]= "abc"
```

```mathematica
In[7]:= TakeLargest[{3, 1, 2}, UpTo[5]]
Out[7]= {3, 2, 1}
```

At most five eigenvalues of a 2 by 2 matrix

```mathematica
In[8]:= Eigenvalues[{{2, 0}, {0, 3}}, UpTo[5]]
Out[8]= {3, 2}
```

## Implementation notes

**What it is.** `UpTo` is a symbol without a C function; `UpTo[n]` stays as it is until another function reads it. Attribute: `Protected`.

**Who reads it.** Each function looks for the head `UpTo` in its own count argument and replaces the count by the smaller of `n` and the number available:

- `Take` and `Drop`: `get_seq_spec_indices` in `src/list/take_drop.c`.
- `Partition`: `src/list/partition.c`, where the block size becomes an upper limit and a shorter last block is kept.
- Spans in `Part`: `span_slot` in `src/part.c`.
- `StringPartition`: `src/strings/stringpartition.c`; the largest and smallest elements: `src/list/setops.c`; `RandomSample`: `src/random.c`.
- `Eigenvalues` and related functions: `src/linalg/eigen.c`; the singular value functions: `src/linalg/svdecomp.c` and `src/linalg/singularvaluelist.c`.
- `FindClusters`: `src/list/find_clusters.c`, where it is the greatest number of clusters allowed.

**Limits.** A function that does not know `UpTo` leaves the call unevaluated. A negative `n` is not a valid count.

**Attributes:** `Protected`.

## References

- Source: [`src/list/take_drop.c`](https://github.com/stblake/mathilda/blob/main/src/list/take_drop.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)
- Tests: [`tests/test_audit_random_number_generation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_random_number_generation.c)

## Notes & additional examples

### Notes

`UpTo[n]` is a count that means "`n`, or as many as there are". It is used in place of a
plain number, for which asking for too many elements is an error.

- It is accepted by `Take`, `Drop`, `Partition`, `Part` spans, `StringTake`, `StringPartition`, `TakeLargest` and its relatives, `RandomSample`, `FindClusters`, and the functions that compute some eigenvalues or singular values.
- `n` must be a nonnegative integer. `UpTo` counts from the beginning; there is no form for the last `n` elements.
- On its own `UpTo[n]` has no value.
