# CountsBy

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`CountsBy[list, f]`**

Gives \<|f\[x\] -\> count, ...|\> tallying elements by f\[x\].

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= CountsBy[Range[10], EvenQ]
Out[1]= <|False -> 5, True -> 5|>
```

### Applications (11)

```mathematica
In[2]:= CountsBy[{1, 2, 3, 4, 5}, EvenQ]
Out[2]= <|False -> 3, True -> 2|>

In[3]:= CountsBy[{-2, -1, 0, 1, 2}, Sign]
Out[3]= <|-1 -> 2, 0 -> 1, 1 -> 2|>

In[4]:= CountsBy[Range[10], Mod[#, 3] &]
Out[4]= <|1 -> 4, 2 -> 3, 0 -> 3|>
```

Words by length

```mathematica
In[5]:= CountsBy[{"fig", "apple", "pear", "plum", "date"}, StringLength]
Out[5]= <|3 -> 1, 5 -> 1, 4 -> 3|>
```

The values of an association are counted

```mathematica
In[6]:= CountsBy[<|a -> 1, b -> 2, c -> 3|>, OddQ]
Out[6]= <|True -> 2, False -> 1|>
```

The operator form

```mathematica
In[7]:= CountsBy[EvenQ][{1, 2, 3}]
Out[7]= <|False -> 2, True -> 1|>
```

A histogram with bins of width 1

```mathematica
In[8]:= KeySort[CountsBy[{3.1, 1.2, 3.7, 1.9, 2.2, 3.3}, Floor]]
Out[8]= <|1 -> 2, 2 -> 1, 3 -> 3|>
```

Odd primes that leave 1 and 3 on division by 4

```mathematica
In[9]:= CountsBy[Prime[Range[2, 100]], Mod[#, 4] &]
Out[9]= <|3 -> 52, 1 -> 47|>
```

Expressions by head

```mathematica
In[10]:= CountsBy[{x, x^2, y, x + y, y^3}, Head]
Out[10]= <|Symbol -> 2, Power -> 2, Plus -> 1|>
```

```mathematica
In[11]:= CountsBy[{1, 1, 2}, Identity] === Counts[{1, 1, 2}]
Out[11]= True

In[12]:= CountsBy[{}, f]
Out[12]= <||>
```

## Implementation notes

**Algorithm.** `builtin_countsby` returns `<|f[x] -> count|>`, tallying the
elements by the value of `f` applied to each. It evaluates `f[x]` once per
element (via the `apply1` helper) and keys the result into a `KeyIndex`: a new
`f`-value is recorded with count 1, a repeat increments the stored counter. The
distinct `f`-values and counts become the association's rules in first-appearance
order. An `Association` argument is tallied over its values by `f`
(`assoc_apply_over_values`).

**Data structures.** A `KeyIndex` open-addressing hash set over the *owned*
`f`-value keys, paired with an `int64_t` count array; the keys are adopted into
the result rules so no second copy is made.

**Complexity / limits.** `O(n)` evaluations of `f` plus `O(n)` hashing. Returns
`NULL` unless the argument is a `List` or association. There is no packed fast
path — `f` is an arbitrary symbolic function applied per element — so a packed
argument is materialised before counting.

**Attributes:** `Protected`.

## References

- T. H. Cormen, C. E. Leiserson, R. L. Rivest and C. Stein, *Introduction to Algorithms*, 3rd ed. (MIT Press, 2009), §11 (hash tables, open addressing).
- Source: [`src/assoc.c`](https://github.com/stblake/mathilda/blob/main/src/assoc.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_forms.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_forms.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)

## Notes & additional examples

### Notes

`CountsBy[list, f]` returns `<|f[x] -> count|>` — a histogram keyed by the value
of `f` applied to each element, in first-appearance order of the `f`-values. It
is `Counts` after bucketing by `f`: `CountsBy[list, Sign]` tallies how many
elements are negative, zero, and positive. Over an association the values are
tallied by `f`.
