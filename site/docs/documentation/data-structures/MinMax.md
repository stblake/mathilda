# MinMax

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MinMax[list]`**

Gives {Min\[list\], Max\[list\]}. Over an association, uses the values.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= MinMax[<|"a" -> 3, "b" -> 1, "c" -> 9|>]
Out[1]= {1, 9}
```

### Applications (10)

{smallest, largest} in one shot

```mathematica
In[2]:= MinMax[{3, 1, 4, 1, 5, 9, 2, 6}]
Out[2]= {1, 9}
```

Over an association, uses the values

```mathematica
In[3]:= MinMax[<|a -> 3, b -> 1, c -> 4|>]
Out[3]= {1, 4}
```

Over all elements of a matrix

```mathematica
In[4]:= MinMax[{{1, 2}, {3, -4}}]
Out[4]= {-4, 3}
```

The range widened by 1 at both ends

```mathematica
In[5]:= MinMax[{1, 5, 3}, 1]
Out[5]= {0, 6}
```

Different amounts below and above

```mathematica
In[6]:= MinMax[{1, 5, 3}, {0, 2}]
Out[6]= {1, 7}
```

A tenth of the range at both ends

```mathematica
In[7]:= MinMax[{1, 5, 3}, Scaled[1/10]]
Out[7]= {3/5, 27/5}
```

Symbols stay

```mathematica
In[8]:= MinMax[{a, 2, 5}]
Out[8]= {Min[2, a], Max[5, a]}
```

The values for no elements

```mathematica
In[9]:= MinMax[{}]
Out[9]= {Infinity, -Infinity}
```

Scale data to the range from 0 to 1

```mathematica
In[10]:= With[{d = {3., 9., 6.}}, (d - First[MinMax[d]])/Subtract @@ Reverse[MinMax[d]]]
Out[10]= {0.0, 1.0, 0.5}
```

```mathematica
In[11]:= MinMax[Table[Sin[x], {x, 0., 6.2, 0.1}]]
Out[11]= {-0.999923, 0.999574}
```

## Implementation notes

**Algorithm.** `builtin_minmax` evaluates `Min[list]` and `Max[list]` and returns the two values in a list. All the rules for exact numbers, symbols, nested lists and empty lists are therefore those of `Min` and `Max`. The argument may be a list, an association (whose values are used), a packed array, an `NDArray` or a linked list.

With a second argument, `minmax_padded` widens the result. A number `d` gives `{min - d, max + d}`, a pair `{d1, d2}` gives `{min - d1, max + d2}`, and `Scaled[s]` uses `s` times the difference between maximum and minimum at both ends.

**Data structures.** None. The list is shared by both calls, not copied, and for a numeric array each call scans the buffer directly.

**Complexity / limits.** Two linear passes over the data. The result for an empty list is `{Infinity, -Infinity}`, the neutral values, so combining it with other ranges is safe. Any other kind of argument leaves the call unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Min](../../data-structures/Min/), [Max](../../data-structures/Max/)

- Source: [`src/list/minmax.c`](https://github.com/stblake/mathilda/blob/main/src/list/minmax.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)
- Tests: [`tests/test_ndarray.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndarray.c)

## Notes & additional examples

### Notes

`MinMax[list]` is `{Min[list], Max[list]}` computed without writing the two calls by
hand. It threads onto the packed-array fast path, so a large numeric vector stays on
the buffer and both extrema come from one data pass each rather than from 10⁶ boxed
elements.
