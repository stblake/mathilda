# Range

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Range[n]`**

generates the list {1, 2, 3, ..., n}.

**`Range[n, m]`**

generates the list {n, n + 1, ..., m - 1, m}.

**`Range[n, m, d]`**

uses step d.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= Range[0, 2 Pi, Pi/2]
Out[1]= {0, 1/2 Pi, Pi, 3/2 Pi, 2 Pi}

In[2]:= Range[Pi]
Out[2]= {1, 2, 3}
```

### Applications (6)

```mathematica
In[3]:= Range[5]
Out[3]= {1, 2, 3, 4, 5}

In[4]:= Range[2, 10, 2]
Out[4]= {2, 4, 6, 8, 10}

In[5]:= Range[0, 1, 1/4]
Out[5]= {0, 1/4, 1/2, 3/4, 1}

In[6]:= Range[10, 1, -1]
Out[6]= {10, 9, 8, 7, 6, 5, 4, 3, 2, 1}

In[7]:= Map[#^2 &, Range[5]]
Out[7]= {1, 4, 9, 16, 25}

In[8]:= Total[Range[100]]
Out[8]= 5050
```

## Implementation notes

`builtin_range` (in `src/list.c`) generates the arithmetic sequence for `Range[imax]` (origin 1, step 1), `Range[imin, imax]`, and `Range[imin, imax, di]`. Bounds may be integers, reals, or rationals (parsed via `is_rational`); a `double` view of each is used only for the loop-termination test (`val <= max_val + 1e-14`, or the reversed test for negative step, with a 1,000,000-element cap). The element values themselves are built exactly: a running `curr_e` starts at `imin` and is advanced each step by `evaluate(Plus[curr_e, di])`, so integer and rational ranges stay exact while any real bound promotes the elements to `EXPR_REAL`. A zero step, or an empty oriented range, yields `{}`; the result is wrapped as `List[...]`.

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Table](../../lists-and-iteration/Table/), [Integer](../../expression-information/Integer/), [Do](../../control-flow/Do/), [Sum](../../calculus/Sum/), [Product](../../calculus/Product/), [List](../../lists-and-iteration/List/), [NDArrayQ](../../packed-arrays/NDArrayQ/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_analytic_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_analytic_review.c)
- Tests: [`tests/test_appell.c`](https://github.com/stblake/mathilda/blob/main/tests/test_appell.c)

## Notes & additional examples

### Notes

`Range[n]` produces the integers `1` through `n`. `Range[n, m]` runs from `n` to
`m` in unit steps, and `Range[n, m, d]` uses step `d`. The step may be an exact
rational, in which case the result stays exact rather than being converted to
floating point. `Range` is the most direct way to build the index list that
`Map`, `Select`, or `Fold` then consume.
