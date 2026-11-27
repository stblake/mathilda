# SameQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

lhs === rhs or SameQ\[lhs, rhs\] yields True if lhs and rhs are structurally identical (head-by-head, argument-by-argument), and False otherwise.  Numerically equal but distinct heads (e.g. 1 and 1.) are NOT considered same. SameQ tests structure, not value, so unlike Equal it holds for Indeterminate === Indeterminate.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

```mathematica
In[1]:= a === a
Out[1]= True

In[2]:= 1 === 1.
Out[2]= False

In[3]:= f[x] === f[x]
Out[3]= True
```

## Implementation notes

`builtin_sameq` tests purely structural identity. With fewer than two arguments it returns `True` by convention; otherwise it compares every argument against the first with `expr_eq` and returns `True` only if all are structurally equal, `False` otherwise. Unlike `Equal`, there is no numeric coercion — `1 === 1.` is `False` — and it never returns `NULL` (the result is always a definite boolean).

- Unlike `Equal`, `SameQ` never stays symbolic and does not coerce numeric
  types, so `2 === 2.0` is `False`.
- Also unlike `Equal`, `SameQ` compares structure rather than value, so
  `Indeterminate === Indeterminate` is `True`.
- **Approximate numbers (v0.6584)** are the same when they differ in at most
  their last ``Internal`$SameQTolerance`` digits (default `Log10[2]`, one bit).
  - The comparison is made at the lower of the two precisions: `1. === 1. +
    2^-52`, ``1`30 === 1`20`` and ``1. === 1`30`` are `True`, and `1. === 1. +
    2^-51` is `False`.
  - It applies at every leaf, so `{1.} === {1. + 2^-52}` and `f[1.] === f[1. +
    2^-52]` are `True`.
  - A subnormal's last bit is one ulp absolute, so `0. === 1.*^-320` is
    `False`.
  - Pattern matching (`MemberQ`, `Count`, `Cases`), `Union` and `Gather` stay
    exact, as in the reference.
  - Known gap: the reference's `DeleteDuplicates` and `Tally` default tests
    also carry the tolerance (`DeleteDuplicates[{1., 1. + 2^-52}]` is `{1.}`).
    Mathilda's hash-based dedup is still exact.
    `DeleteDuplicates[list, SameQ]` applies it.

**Attributes:** `Protected`.

## References

**See also:** [Equal](../../comparisons/Equal/), [MemberQ](../../expression-information/MemberQ/), [Count](../../data-structures/Count/), [Cases](../../data-structures/Cases/), [Union](../../structural-manipulation/Union/), [Gather](../../data-structures/Gather/), [DeleteDuplicates](../../data-structures/DeleteDuplicates/), [Tally](../../data-structures/Tally/)

- Source: [`src/comparisons.c`](https://github.com/stblake/mathilda/blob/main/src/comparisons.c)
- Specification: [`docs/spec/builtins/comparisons.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/comparisons.md)
- Tests: [`tests/test_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_comparisons.c)
- Tests: [`tests/test_context.c`](https://github.com/stblake/mathilda/blob/main/tests/test_context.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_dsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve.c)

## Notes & additional examples

### Notes

`SameQ` (`===`) is a structural test that always returns `True` or `False`. Numerically equal but distinct heads, such as `1` (Integer) and `1.` (Real), are not the same.
