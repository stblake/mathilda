# Min

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Min[x1, x2, ...]`**

yields the numerically smallest of the xi.

**`Min[{x1, x2, ...}, {y1, ...}, ...]`**

yields the smallest element of any of the lists.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= MinMax[<|"a" -> 3, "b" -> 1, "c" -> 9|>]
Out[1]= {1, 9}
```

### Applications (11)

```mathematica
In[2]:= Min[3, 7, 2]
Out[2]= 2

In[3]:= Min[1/3, 2/7, 5/11]
Out[3]= 2/7

In[4]:= Min[x, 0, Infinity]
Out[4]= Min[0, x]

In[5]:= Min[{}]
Out[5]= Infinity
```

Lists are flattened

```mathematica
In[6]:= Min[{{1, 2}, {0, 5}}]
Out[6]= 0
```

Exact numbers are compared by value

```mathematica
In[7]:= Min[2, Pi, E]
Out[7]= 2
```

Only the smallest number is kept beside a symbol

```mathematica
In[8]:= Min[3, x, 1]
Out[8]= Min[1, x]
```

The values of an association

```mathematica
In[9]:= Min[<|a -> 3, b -> 2|>]
Out[9]= 2
```

The minimum of each row

```mathematica
In[10]:= Map[Min, {{4, 2}, {7, 9}}]
Out[10]= {2, 7}
```

The lower end

```mathematica
In[11]:= Min[Interval[{1, 3}]]
Out[11]= 1
```

The distance to the nearest point

```mathematica
In[12]:= Min[Norm[{1, 2} - #] & /@ {{4, 6}, {1, 3}, {0, 0}}]
Out[12]= 1
```

## Implementation notes

**Algorithm.** `builtin_min` works in stages. An association is replaced by its values. A packed array or `NDArray` is scanned in its buffer by `ndred_min`, and array arguments among others are reduced first. An `Interval` is replaced by its lowest end point. Then lists are spliced into the argument sequence, one level for each evaluation, until none are left.

For the remaining arguments, `Indeterminate` makes the result `Indeterminate`, an explicit complex number gives the message `Min::nord`, and `-Infinity` is returned at once. Otherwise one pass keeps the smallest of the real numeric quantities. These include exact constants such as `Pi` and `Sqrt[2]`, which are compared by value and returned in exact form. `Infinity` is dropped. Everything else is collected as symbolic, without adjacent repetitions.

If only one thing is left it is the result; otherwise the result is `Min[number, symbols...]`. `Min[]` and `Min[{}]` are `Infinity`.

**Data structures.** An array of symbolic arguments and one current minimum.

**Complexity / limits.** Linear in the number of elements, without sorting beyond the canonical order of the arguments. Symbols are not compared using assumptions, so `Min[x, x + 1]` stays as it is.

**Attributes:** `Flat`, `NumericFunction`, `OneIdentity`, `Orderless`, `Protected`.

## References

**See also:** [Max](../../data-structures/Max/), [MinMax](../../data-structures/MinMax/)

- Source: [`src/list/minmax.c`](https://github.com/stblake/mathilda/blob/main/src/list/minmax.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)

## Notes & additional examples

### Notes

`Min[x1, x2, ...]` returns the numerically smallest argument, and `Min` of
several lists returns the smallest element across all of them. Comparisons are
exact, so rationals are ordered without converting to floating point —
`Min[1/3, 2/7, 5/11]` correctly picks `2/7`. With symbolic arguments `Min` stays
unevaluated but still prunes operands it can decide: `Min[x, 0, Infinity]` drops
`Infinity` (which can never be a minimum) and returns `Min[0, x]`. The empty case
`Min[{}]` returns `Infinity`, the identity element of minimisation — the value
that leaves any subsequent `Min` unchanged.
