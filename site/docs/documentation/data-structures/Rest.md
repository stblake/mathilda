# Rest

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Rest[expr]`**

gives all but the first element of expr. On a LinkedList it gives a new LinkedList (Rest::norest when empty).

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
In[4]:= Rest[{a, b, c, d}]
Out[4]= {b, c, d}
```

The head is kept

```mathematica
In[5]:= Rest[f[x, y, z]]
Out[5]= f[y, z]
```

```mathematica
In[6]:= Rest[a + b + c]
Out[6]= b + c
```

An association without its first entry

```mathematica
In[7]:= Rest[<|a -> 1, b -> 2, c -> 3|>]
Out[7]= <|b -> 2, c -> 3|>
```

```mathematica
In[8]:= Rest[{x}]
Out[8]= {}
```

A table without its header

```mathematica
In[9]:= Rest[{{"name", "age"}, {"Ann", 31}, {"Bob", 27}}]
Out[9]= {{"Ann", 31}, {"Bob", 27}}
```

Ratios of neighbours

```mathematica
In[10]:= Rest[{1, 3, 6, 10}]/Most[{1, 3, 6, 10}]
Out[10]= {3, 2, 5/3}
```

Recursion over a list

```mathematica
In[11]:= total[{}] = 0; total[list_] := First[list] + total[Rest[list]]; total[{3, 4, 5}]
Out[11]= 12
```

Nothing to drop, so it stays as it is, with a message

```mathematica
In[12]:= Quiet[Rest[{}]]
Out[12]= Rest[{}]
```

```mathematica
In[13]:= Rest[Range[6]] === Drop[Range[6], 1]
Out[13]= True
```

## Implementation notes

**Algorithm.** `builtin_rest` makes a new expression with the same head and all arguments from the second on. The evaluator evaluates the result, so a sum with one term left becomes that term. An association keeps its head, and its remaining entries keep their keys.

For a packed array or `NDArray`, `ndstruct_head_tail` copies everything after the first row in one block and returns an array of the same type. When it cannot, for example because nothing would be left, `ndstruct_delist_repack` does the work on an ordinary list. Linked lists have their own routine.

An atom gives the message `normal`, and an expression without arguments gives `norest` (`most_rest_decline`). The call then stays unevaluated.

**Data structures.** A new array of argument pointers; the elements are shared with the original by reference count.

**Complexity / limits.** Linear in the number of elements. A recursion that calls `Rest` at every step is quadratic in the length of the list, and its depth is limited by `$RecursionLimit`; `Fold` or `Scan` avoids both. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [First](../../data-structures/First/), [Last](../../data-structures/Last/), [Most](../../data-structures/Most/), [Take](../../data-structures/Take/), [Drop](../../data-structures/Drop/)

- Source: [`src/part.c`](https://github.com/stblake/mathilda/blob/main/src/part.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)

## Notes & additional examples

### Notes

- `Rest[expr]` is `expr` without its first element, the same as `Drop[expr, 1]`. `Prepend[Rest[list], First[list]]` is the list again.
- An expression without elements gives the message `Rest::norest`, and an atom `Rest::normal`.
- See also `First`, `Most`, `Last`, `Drop`.
