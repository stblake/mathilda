# RotateLeft

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RotateLeft[expr, n]`**

Rotates the elements of expr n positions to the left.

**`RotateLeft[expr]`**

Rotates one position to the left.

**`RotateLeft[expr, {n1, n2, ...}]`**

Rotates successive levels of expr by n1, n2, ....

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

By one place: the first element moves to the end

```mathematica
In[1]:= RotateLeft[{a, b, c, d}]
Out[1]= {b, c, d, a}
```

```mathematica
In[2]:= RotateLeft[{a, b, c, d, e}, 2]
Out[2]= {c, d, e, a, b}
```

A negative amount rotates to the right

```mathematica
In[3]:= RotateLeft[{a, b, c, d}, -1]
Out[3]= {d, a, b, c}
```

Amounts are taken modulo the length, so 6 acts as 2

```mathematica
In[4]:= RotateLeft[{a, b, c, d}, 6]
Out[4]= {c, d, a, b}
```

One amount for each level: here the columns move

```mathematica
In[5]:= RotateLeft[{{1, 2, 3}, {4, 5, 6}}, {0, 1}]
Out[5]= {{2, 3, 1}, {5, 6, 4}}
```

Any head

```mathematica
In[6]:= RotateLeft[f[a, b, c]]
Out[6]= f[b, c, a]
```

The alphabet of a Caesar cipher with shift 3

```mathematica
In[7]:= StringJoin[RotateLeft[CharacterRange["a", "z"], 3]]
Out[7]= "defghijklmnopqrstuvwxyzabc"
```

Differences of neighbours, with the last one wrapping round

```mathematica
In[8]:= v = {1, 4, 9, 16, 25}; RotateLeft[v] - v
Out[8]= {3, 5, 7, 9, -24}
```

## Implementation notes

**Algorithm.** `builtin_rotateleft` and `builtin_rotateright` share `rotate_entry`. It checks the arguments and calls `rotate_rec`, which reduces the amount modulo the length, turns it into an offset between 0 and the length minus 1 (negated for a rotation to the right), and builds the new expression by reading element `i` from place `i + offset`, wrapping at the end. With a list of amounts it goes one level down for each entry; with a single amount only the first level is rotated.

**Data structures.** Ordinary expressions with shared elements. A packed list or `NDArray` is rotated on its buffer by `ndstruct_rotate`, which copies whole blocks of memory; this makes rotation a fast way to shift grids in array computations with periodic boundaries.

**Complexity / limits.** Linear in the number of elements at the rotated levels, whatever the amount. An empty list is returned unchanged. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [RotateRight](../../structural-manipulation/RotateRight/)

- Source: [`src/list/rotate.c`](https://github.com/stblake/mathilda/blob/main/src/list/rotate.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)
- Tests: [`tests/test_discrete_region_plot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_discrete_region_plot.c)

## Notes & additional examples

### Notes

- `RotateLeft[expr, n]` moves every element `n` places to the left; those that leave the front come back at the end. The default is `n = 1`.
- `RotateLeft[expr, {n1, n2, ...}]` rotates by `n1` at the first level, `n2` at the second, and so on.
- `RotateLeft[expr, n]` is the same as `RotateRight[expr, -n]`.
- A symbolic amount leaves the call unevaluated; a number that is not an integer does so with the message `RotateLeft::rspec`.
