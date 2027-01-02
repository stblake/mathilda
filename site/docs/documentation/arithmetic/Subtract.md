# Subtract

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

x - y or Subtract\[x, y\] represents x - y; rewritten by the evaluator to Plus\[x, Times\[-1, y\]\] so it inherits Plus's flattening and ordering.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

```mathematica
In[1]:= 7 - 3
Out[1]= 4

In[2]:= Subtract[7, 3]
Out[2]= 4

In[3]:= a - b - c
Out[3]= a - b - c
```

Exact arithmetic

```mathematica
In[4]:= Subtract[10, 3/4]
Out[4]= 37/4
```

Lists of equal length subtract element by element

```mathematica
In[5]:= Subtract[{5, 6}, {1, 2}]
Out[5]= {4, 4}
```

A number is subtracted from every element

```mathematica
In[6]:= {5, 6} - 1
Out[6]= {4, 5}
```

Stored as a sum with a term multiplied by -1

```mathematica
In[7]:= FullForm[p - q]
Out[7]= Plus[p, Times[-1, q]]
```

Repeated subtraction, ((10 - 1) - 2) - 3

```mathematica
In[8]:= Fold[Subtract, 10, {1, 2, 3}]
Out[8]= 4
```

No value can be assigned

```mathematica
In[9]:= Subtract[Infinity, Infinity]
Out[9]= Indeterminate
```

## Implementation notes

**Algorithm.** `builtin_subtract` takes exactly two arguments and returns `Plus[a, Times[-1, b]]`. It does no arithmetic itself: the evaluator then evaluates the sum with `builtin_plus` and `builtin_times`, which fold numbers, collect like terms and sort. That is why no result contains the head `Subtract`, and why the operator form `a - b`, which the parser writes as the same sum, behaves identically.

**Complexity / limits.** Constant work before the sum is evaluated. A call with any other number of arguments stays unevaluated. Exact numbers stay exact, and one machine number makes the result a machine number. `Infinity - Infinity` is `Indeterminate`. Attributes: `Listable`, `NumericFunction`, `Protected`; packed arrays and `NDArray` arguments are subtracted on their buffers by the `Plus` and `Times` kernels.

**Attributes:** `Listable`, `NumericFunction`, `Protected`.

## References

- Source: [`src/arithmetic.c`](https://github.com/stblake/mathilda/blob/main/src/arithmetic.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_audit_uncategorised.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_uncategorised.c)
- Tests: [`tests/test_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_core.c)
- Tests: [`tests/test_numeric_tower_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_review.c)
- Tests: [`tests/test_packed_list.c`](https://github.com/stblake/mathilda/blob/main/tests/test_packed_list.c)

## Notes & additional examples

### Notes

`x - y` is rewritten to `Plus[x, Times[-1, y]]`, so subtraction inherits Plus's flattening and canonical ordering rather than existing as a distinct head in the result.
