# ByteCount

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ByteCount[expr]`**

gives the number of bytes used internally by Mathilda to store expr.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

One number

```mathematica
In[1]:= ByteCount[5]
Out[1]= 56
```

Large integers need more memory

```mathematica
In[2]:= ByteCount[2^10000] > ByteCount[2^1000]
Out[2]= True
```

A list with three symbols: the list, its head and the elements

```mathematica
In[3]:= ByteCount[{a, b, c}]
Out[3]= 315
```

A packed list of integers takes 8 bytes for each element

```mathematica
In[4]:= ByteCount[Range[1000]]
Out[4]= 8064
```

General expressions need far more

```mathematica
In[5]:= ByteCount[Table[f[i], {i, 1000}]]
Out[5]= 186117
```

The cost of 900 more digits

```mathematica
In[6]:= ByteCount[N[Pi, 1000]] - ByteCount[N[Pi, 100]]
Out[6]= 376
```

Only the nonzero elements are stored

```mathematica
In[7]:= ByteCount[SparseArray[{1 -> 1}, 10^6]] < 1000
Out[7]= True
```

Shared parts are counted each time they occur

```mathematica
In[8]:= v = Range[10^5]; {ByteCount[f[v, v]] > 2 ByteCount[v], ByteCount[v] == 64 + 8 10^5}
Out[8]= {True, True}
```

## Implementation notes

**Algorithm.** `builtin_bytecount` calls `byte_count_internal`, which walks the expression with an
explicit stack, so that deep nesting cannot overflow the C stack, and adds `byte_count_node` for
each node. A node costs `sizeof(Expr)` plus its own storage:

- a symbol or string: its characters;
- a function node: one pointer for each argument;
- a big integer: its GMP limbs; an MPFR number: its significand;
- a packed list or `NDArray`: the dimensions and the numeric buffer;
- a `SparseArray`: the index arrays and the stored values; a `LinkedList`: its blocks.

**Limits.** Shared nodes are counted at every occurrence, as if the expression were copied. Overhead
of the memory allocator, and the definitions of the symbols that occur, are not included.

**Complexity.** Linear in the number of nodes; constant for a packed list. Attribute:
`Protected`.

- `Protected`.
- Uses `sizeof()` in C and measures the internal AST memory allocation boundaries, dynamically capturing sizes of individual strings, symbols, allocated blocks, arrays, and expression structs.
- Counts the payload of leaf atoms that own out-of-node storage: `EXPR_BIGINT` (GMP limbs), `EXPR_NDARRAY` (the `dims[]` array plus the flat data buffer, sized by element count and dtype width), and `EXPR_MPFR` (significand storage, scaling with precision). For an `NDArray`, the buffer dominates, so `ByteCount` scales with the number of elements and the dtype's bytes-per-element.
- The walk is iterative, so an expression of any nesting depth is measured (`ByteCount[Nest[f, x, 200000]]` is an integer; audit ByteCount#1).
- A `SparseArray` counts its payload -- dims, the index pattern (row pointers
  and each stored entry's coordinates), the value buffer and the background --
  so the count grows with the stored entries (it was a flat 56).

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [NDArray](../../linear-algebra/NDArray/), [SparseArray](../../data-structures/SparseArray/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_interp_fastpath.c`](https://github.com/stblake/mathilda/blob/main/tests/test_interp_fastpath.c)
- Tests: [`tests/test_linkedlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist.c)

## Notes & additional examples

### Notes

`ByteCount[expr]` gives the number of bytes used to store `expr`. Parts that occur more than once are
counted once per occurrence even if they share memory, so the actual use can be smaller. The
numbers depend on the version and the platform; use them to compare representations. For the
memory of the whole process use `MemoryInUse`.
