# Reverse

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Reverse[expr]`**

reverses the order of elements in expr. Reverse\[expr, n\] or Reverse\[expr, {n1, n2, ...}\] reverses at the given levels. On a LinkedList it gives a new LinkedList.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

```mathematica
In[1]:= Reverse[{a, b, c, d}]
Out[1]= {d, c, b, a}
```

Only the top level is reversed: the rows change places

```mathematica
In[2]:= Reverse[{{1, 2}, {3, 4}}]
Out[2]= {{3, 4}, {1, 2}}
```

Level 2: each row is reversed

```mathematica
In[3]:= Reverse[{{1, 2}, {3, 4}}, 2]
Out[3]= {{2, 1}, {4, 3}}
```

Both levels: the matrix is rotated by 180 degrees

```mathematica
In[4]:= Reverse[{{1, 2}, {3, 4}}, {1, 2}]
Out[4]= {{4, 3}, {2, 1}}
```

Any head

```mathematica
In[5]:= Reverse[f[a, b, c]]
Out[5]= f[c, b, a]
```

The entries of an association

```mathematica
In[6]:= Reverse[<|"a" -> 1, "b" -> 2|>]
Out[6]= <|"b" -> 2, "a" -> 1|>
```

Reversing the digits of a number

```mathematica
In[7]:= FromDigits[Reverse[IntegerDigits[1234]]]
Out[7]= 4321
```

The palindromes between 100 and 200

```mathematica
In[8]:= Select[Range[100, 200], IntegerDigits[#] === Reverse[IntegerDigits[#]] &]
Out[8]= {101, 111, 121, 131, 141, 151, 161, 171, 181, 191}
```

## Implementation notes

**Algorithm.** `builtin_reverse` checks the level argument (`reverse_levels_ok`: a positive integer or a list of them) and calls `reverse_rec`. At each level down to the deepest one requested, this builds a new expression with the same head, taking the elements backwards when `should_reverse_at_level` says so and forwards otherwise. Parts below the deepest requested level are shared with the input, not copied. In an association the entries are the elements, and the next level is the value of each entry, so keys are never exchanged with values. `Rational` and `Complex` numbers are atoms and are not entered.

**Data structures.** Ordinary expressions. A packed list or `NDArray` is reversed on its buffer by `ndstruct_reverse`, and other containers such as `LinkedList` have their own version.

**Complexity / limits.** Linear in the number of elements down to the deepest level. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Rational](../../arithmetic/Rational/), [Complex](../../arithmetic/Complex/)

- Source: [`src/list/reverse.c`](https://github.com/stblake/mathilda/blob/main/src/list/reverse.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_structural_manipulation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_structural_manipulation.c)

## Notes & additional examples

### Notes

- `Reverse[expr]` reverses the elements at the top level, `Reverse[expr, n]` those at level `n`, and `Reverse[expr, {n1, n2, ...}]` those at each of the listed levels.
- Levels must be positive integers; anything else gives `Reverse::ilsmp`. An atom has no elements and gives an error message. In both cases the call stays unevaluated.
- For a string use `StringReverse`. To sort in descending order use `ReverseSort` instead of reversing a sorted list.
