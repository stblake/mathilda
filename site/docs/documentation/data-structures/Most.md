# Most

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Most[expr]`**

gives all but the last element of expr. On a LinkedList it gives a new LinkedList (Most::nomost when empty).

## Examples (13)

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

### Applications (10)

```mathematica
In[4]:= Most[{a, b, c, d}]
Out[4]= {a, b, c}
```

The head is kept

```mathematica
In[5]:= Most[f[x, y, z]]
Out[5]= f[x, y]
```

```mathematica
In[6]:= Most[a + b + c]
Out[6]= a + b
```

An association without its last entry

```mathematica
In[7]:= Most[<|a -> 1, b -> 2, c -> 3|>]
Out[7]= <|a -> 1, b -> 2|>
```

```mathematica
In[8]:= Most[{x}]
Out[8]= {}
```

Without the last row

```mathematica
In[9]:= Most[{{1, 2}, {3, 4}, {5, 6}}]
Out[9]= {{1, 2}, {3, 4}}
```

Without the last column

```mathematica
In[10]:= Map[Most, {{1, 2, 3}, {4, 5, 6}}]
Out[10]= {{1, 2}, {4, 5}}
```

Differences of neighbours

```mathematica
In[11]:= Rest[{1, 4, 9, 16, 25}] - Most[{1, 4, 9, 16, 25}]
Out[11]= {3, 5, 7, 9}
```

The proper divisors

```mathematica
In[12]:= Most[Divisors[28]]
Out[12]= {1, 2, 4, 7, 14}
```

Nothing to drop, so it stays as it is, with a message

```mathematica
In[13]:= Quiet[Most[{}]]
Out[13]= Most[{}]
```

## Implementation notes

**Algorithm.** `builtin_most` makes a new expression with the same head and all arguments except the last. The evaluator then evaluates the result, so `Most[a + b]` is `a` and not `Plus[a]`. An association keeps its head and so remains an association.

A packed array or `NDArray` is handled by `ndstruct_head_tail`, which copies all rows except the last in one block and returns an array of the same type. If that is not possible, for example when only one row would be left to drop, `ndstruct_delist_repack` does it on an ordinary list. Linked lists have their own routine.

An atom gives the message `normal`, and an expression without arguments gives `norest` (`most_rest_decline`). The call then stays unevaluated.

**Data structures.** A new array of argument pointers; the elements themselves are shared with the original by reference count.

**Complexity / limits.** Linear in the number of elements, because the pointers are copied. Removing elements one at a time in a loop is therefore quadratic; use `Take` or `Drop` with a count. Attribute: `Protected`.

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

- `Most[expr]` is `expr` without its last element, the same as `Drop[expr, -1]`. `Join[Most[list], {Last[list]}]` is the list again.
- An expression without elements gives the message `Most::norest`, and an atom `Most::normal`.
- See also `Last`, `Rest`, `First`, `Drop`.
