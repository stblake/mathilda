# Most

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Most[expr]`**

gives all but the last element of expr. On a LinkedList it gives a new LinkedList (Most::nomost when empty).

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= First[<|"a" -> 10, "b" -> 20|>] In[1b]:= First[<||>, 0] Out[1b]= 0
Out[1]= $Failed

In[2]:= Rest[<|"a" -> 10, "b" -> 20, "c" -> 30|>]
Out[2]= <|"b" -> 20, "c" -> 30|>

In[3]:= Take[<|"a" -> 1, "b" -> 2, "c" -> 3|>, 2]
Out[3]= <|"a" -> 1, "b" -> 2|>
```

### Applications (1)

```mathematica
In[4]:= Most[{a,b,c,d}]
Out[4]= {a, b, c}
```

## Implementation notes

**Algorithm.** `builtin_most` returns a copy of the input with its last element dropped: it
copies args `0 .. n−2` into a new function node with the same head. Returns `NULL` (unevaluated)
for atoms or empty expressions.

**Attributes:** `Protected`.

## References

**See also:** [First](../../data-structures/First/), [Last](../../data-structures/Last/), [Rest](../../data-structures/Rest/), [Take](../../data-structures/Take/), [Drop](../../data-structures/Drop/)

- Source: [`src/part.c`](https://github.com/stblake/mathilda/blob/main/src/part.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_audit_time_and_date.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_time_and_date.c)

## Notes & additional examples

### Notes

`Most[expr]` drops the last element; it is the complement of `Last`.
