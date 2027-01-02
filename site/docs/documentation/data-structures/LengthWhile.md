# LengthWhile

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LengthWhile[list, crit]`**

Gives the length of the longest leading run of elements e for which crit\[e\] is True. Over an association, tests values.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= TakeWhile[<|"a" -> 1, "b" -> 2, "c" -> 5, "d" -> 1|>, # < 3 &]
Out[1]= <|"a" -> 1, "b" -> 2|>

In[2]:= LengthWhile[<|"a" -> 1, "b" -> 2, "c" -> 5|>, # < 3 &]
Out[2]= 2
```

### Applications (10)

Leading run stops at -1

```mathematica
In[3]:= LengthWhile[{1, 2, 3, -1, 5}, Positive]
Out[3]= 3
```

Stops at 7, even though 8 follows

```mathematica
In[4]:= LengthWhile[{2, 4, 6, 7, 8}, EvenQ]
Out[4]= 3
```

All of them

```mathematica
In[5]:= LengthWhile[{1, 2, 3}, # < 10 &]
Out[5]= 3
```

The first already fails

```mathematica
In[6]:= LengthWhile[{5, 1}, EvenQ]
Out[6]= 0
```

The values of an association are tested

```mathematica
In[7]:= LengthWhile[<|a -> 1, b -> 3, c -> 4|>, OddQ]
Out[7]= 2
```

Any head

```mathematica
In[8]:= LengthWhile[f[1, 1, 2], # == 1 &]
Out[8]= 2
```

Terms of the harmonic series needed to reach 4

```mathematica
In[9]:= LengthWhile[Accumulate[1/Range[100]], # < 4 &] + 1
Out[9]= 31
```

```mathematica
In[10]:= LengthWhile[IntegerDigits[11101, 10], # == 1 &]
Out[10]= 3
```

An undecided test counts as a failure

```mathematica
In[11]:= LengthWhile[{a, b}, # > 0 &]
Out[11]= 0
```

```mathematica
In[12]:= With[{list = {2, 4, 5, 6}}, Take[list, LengthWhile[list, EvenQ]] === TakeWhile[list, EvenQ]]
Out[12]= True
```

## Implementation notes

**Algorithm.** `builtin_lengthwhile` returns the length of the leading run of
elements for which `crit` gives `True`, stopping at the first failure. It tries a
compiled-predicate fast path first: `pred_run_length` compiles `crit` and scans a
machine buffer directly, so for a numeric predicate nothing is boxed and the answer
is just the count. Failing that, a visible `NDArray` is materialised and repacked
(`ndstruct_delist_repack`), and otherwise `leading_run_length` walks the elements one
by one (for an association it tests the *values*).

**Data structures.** A packed numeric buffer on the compiled path; plain `Expr`
element pointers on the interpreted path. Only a count is returned, so nothing is
copied.

**Complexity / limits.** O(k) where `k` is the run length — the scan stops at the
first element that fails `crit`, so a predicate that fails immediately is O(1).
`TakeWhile` returns the run itself rather than its length.

**Attributes:** `Protected`.

## References

**See also:** [TakeWhile](../../data-structures/TakeWhile/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)

## Notes & additional examples

### Notes

Only the *leading* run counts: the scan halts at the first element failing the
predicate, so later passing elements are not counted. A numeric predicate takes a
compiled buffer scan that builds nothing. `TakeWhile` returns that leading run as a
collection instead of its length.
