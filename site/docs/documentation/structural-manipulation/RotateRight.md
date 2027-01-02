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

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

By one place: the last element moves to the front

```mathematica
In[1]:= RotateRight[{a, b, c, d}]
Out[1]= {d, a, b, c}
```

```mathematica
In[2]:= RotateRight[{a, b, c, d, e}, 2]
Out[2]= {d, e, a, b, c}
```

A negative amount rotates to the left

```mathematica
In[3]:= RotateRight[{a, b, c, d}, -1]
Out[3]= {b, c, d, a}
```

One amount for each level: here the columns move

```mathematica
In[4]:= RotateRight[{{1, 2, 3}, {4, 5, 6}}, {0, 1}]
Out[4]= {{3, 1, 2}, {6, 4, 5}}
```

The rows of the identity matrix, as a circulant matrix

```mathematica
In[5]:= NestList[RotateRight, {1, 0, 0}, 2]
Out[5]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

The sum of the two neighbours of each cell on a ring

```mathematica
In[6]:= u = {0, 0, 1, 0, 0, 0}; RotateRight[u] + RotateLeft[u]
Out[6]= {0, 1, 0, 1, 0, 0}
```

The two functions undo each other

```mathematica
In[7]:= RotateLeft[RotateRight[{a, b, c, d}, 3], 3]
Out[7]= {a, b, c, d}
```

## Implementation notes

**Algorithm.** `builtin_rotateright` is `rotate_entry` with the direction set to the right. The amount is checked, and `rotate_rec` reduces it modulo the length and negates it, giving an offset between 0 and the length minus 1; element `i` of the result is then read from place `i + offset` of the input, wrapping at the end. A list of amounts is applied level by level, one entry for each level; with a single amount only the first level is rotated. An association is rotated by its entries.

**Data structures.** Ordinary expressions with shared elements. A packed list or `NDArray` is rotated on its buffer by `ndstruct_rotate`, which copies whole blocks of memory.

**Complexity / limits.** Linear in the number of elements at the rotated levels, whatever the amount. A symbolic amount leaves the call unevaluated, and a number that is not an integer does so with the message `RotateRight::rspec`. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [RotateLeft](../../structural-manipulation/RotateLeft/)

- Source: [`src/list/rotate.c`](https://github.com/stblake/mathilda/blob/main/src/list/rotate.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)

## Notes & additional examples

### Notes

- `RotateRight[expr, n]` moves every element `n` places to the right; those that leave the end come back at the front. The default is `n = 1`.
- `RotateRight[expr, {n1, n2, ...}]` rotates by `n1` at the first level, `n2` at the second, and so on.
- `RotateRight[expr, n]` is the same as `RotateLeft[expr, -n]`.
- To shift without wrapping, pad and cut instead, for instance with `PadLeft`.
