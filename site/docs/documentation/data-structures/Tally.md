# Tally

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Tally[list]`**

counts the number of occurrences of each distinct element in list.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Tally[<|"a" -> 1, "b" -> 1, "c" -> 2|>]
Out[1]= {{1, 2}, {2, 1}}

In[2]:= Commonest[<|"a" -> 1, "b" -> 1, "c" -> 2|>]
Out[2]= {1}
```

### Applications (3)

```mathematica
In[3]:= Tally[{a, b, a, c, b, a}]
Out[3]= {{a, 3}, {b, 2}, {c, 1}}

In[4]:= Tally[Table[Mod[n^2, 5], {n, 0, 20}]]
Out[4]= {{0, 5}, {1, 8}, {4, 8}}

In[5]:= Tally[Table[GCD[n, 12], {n, 1, 12}]]
Out[5]= {{1, 4}, {2, 2}, {3, 2}, {4, 2}, {6, 1}, {12, 1}}
```

## Implementation notes

**Algorithm.** `builtin_tally` counts distinct elements, returning `{element, multiplicity}`
pairs in first-occurrence order. With the default sameness test it uses a chained hash table
(`expr_hash` for bucketing, `expr_eq` for equality) for `O(n)` expected counting; with a custom
two-argument test it falls back to an `O(n²)` linear scan, evaluating `test[a, b]` per
comparison. Multiplicities are tracked in a parallel `int64_t` array.

**Attributes:** `Protected`.

## References

**See also:** [Commonest](../../statistics/Commonest/), [Counts](../../data-structures/Counts/), [CountsBy](../../data-structures/CountsBy/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)

## Notes & additional examples

### Notes

`Tally[list]` returns `{element, count}` pairs for each distinct element, in the
order of first appearance. It is a compact way to read off the distribution of a
computed sequence — for example, the multiplicities of the quadratic residues
mod 5 (`{0, 1, 4}` appearing 5, 8, and 8 times among `n = 0 .. 20`), or the
divisor structure of `GCD[n, 12]`.
