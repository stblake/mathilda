# KeySelect

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`KeySelect[assoc, pred]`**

Keeps the entries whose key satisfies pred.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= KeySelect[<|1 -> 10, 2 -> 20, 3 -> 30|>, EvenQ]
Out[1]= <|2 -> 20|>
```

### Applications (10)

Keep even-numbered keys

```mathematica
In[2]:= KeySelect[<|1 -> a, 2 -> b, 3 -> c, 4 -> d|>, EvenQ]
Out[2]= <|2 -> b, 4 -> d|>
```

```mathematica
In[3]:= KeySelect[<|1 -> a, 2 -> b, 3 -> c, 4 -> d|>, OddQ]
Out[3]= <|1 -> a, 3 -> c|>

In[4]:= KeySelect[<|"apple" -> 3, "pear" -> 5, "avocado" -> 2|>, StringStartsQ["a"]]
Out[4]= <|"apple" -> 3, "avocado" -> 2|>
```

The operator form

```mathematica
In[5]:= KeySelect[EvenQ][<|1 -> a, 2 -> b|>]
Out[5]= <|2 -> b|>
```

By type of key

```mathematica
In[6]:= KeySelect[<|a -> 1, 2 -> x, "s" -> y|>, StringQ]
Out[6]= <|"s" -> y|>
```

```mathematica
In[7]:= KeySelect[<|1 -> a, 2 -> b, 3 -> c|>, # > 1 &]
Out[7]= <|2 -> b, 3 -> c|>
```

Years in a range

```mathematica
In[8]:= KeySelect[<|2020 -> 11, 2021 -> 14, 2022 -> 9|>, 2021 <= # <= 2022 &]
Out[8]= <|2021 -> 14, 2022 -> 9|>
```

```mathematica
In[9]:= KeySelect[<|a -> 1, b -> 2|>, MemberQ[{b, c}, #] &] === KeyTake[<|a -> 1, b -> 2|>, {b, c}]
Out[9]= True
```

Select tests the values instead

```mathematica
In[10]:= Select[<|1 -> 10, 2 -> 25|>, OddQ]
Out[10]= <|2 -> 25|>
```

Nothing passes

```mathematica
In[11]:= KeySelect[<|a -> 1|>, EvenQ]
Out[11]= <||>
```

## Implementation notes

**Algorithm.** `builtin_keyselect` keeps the entries whose *key* passes a predicate.
For each entry it forms `pred[key]` (`apply1`), evaluates it, and keeps the whole
entry only when the verdict is literally the symbol `True`; any other result drops
the entry. The surviving entries, in their original order, form a fresh
`Association`.

**Data structures.** A single `Expr**` output array sized to the entry count; the
predicate application is a throwaway evaluated per key.

**Complexity / limits.** O(n), one predicate evaluation per entry. The companion
`KeySelect` tests keys; `Select` (and `Discard`) over an association test the values
instead. A non-`True` verdict — including an unevaluated predicate call — counts as
rejection.

**Attributes:** `Protected`.

## References

- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)

## Notes & additional examples

### Notes

The predicate is applied to each key; an entry is kept only when the result is
exactly `True`. Order is preserved. To filter by the values rather than the keys, use
`Select` over the association.
