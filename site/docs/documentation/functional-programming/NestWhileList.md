# NestWhileList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NestWhileList[f, expr, test]`**

generates the list {expr, f\[expr\], f\[f\[expr\]\], ...} continuing while test applied to the most recent result yields True.

**`NestWhileList[f, expr, test, m]`**

supplies the most recent m results as arguments to test.

**`NestWhileList[f, expr, test, All]`**

supplies all results so far as arguments to test.

**`NestWhileList[f, expr, test, {mmin, mmax}]`**

delays testing until at least mmin results exist, then passes up to mmax.

**`NestWhileList[f, expr, test, m, max]`**

applies f at most max times.

**`NestWhileList[f, expr, test, m, max, n]`**

appends n additional applications of f to the list.

**`NestWhileList[f, expr, test, m, max, -n]`**

drops the last n elements from the list.

**`NestWhileList[f, expr, UnsameQ, 2]`**

is equivalent to FixedPointList\[f, expr\].

**`NestWhileList[f, expr, test, All]`**

is equivalent to

**`NestWhileList[f, expr, test, {1, Infinity}].`**

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (11)

```mathematica
In[1]:= NestWhileList[#/2 &, 123456, EvenQ]
Out[1]= {123456, 61728, 30864, 15432, 7716, 3858, 1929}

In[2]:= NestWhileList[Log, 100., # > 0 &]
Out[2]= {100.0, 4.60517, 1.52718, 0.423423, -0.859384}

In[3]:= NestWhileList[Floor[#/2] &, 20, UnsameQ, 2, 4]
Out[3]= {20, 10, 5, 2, 1}

In[4]:= NestWhileList[Floor[#/2] &, 20, # > 1 &, 1, Infinity]
Out[4]= {20, 10, 5, 2, 1}

In[5]:= NestWhileList[Floor[#/2] &, 20, # > 1 &, 1, Infinity, 1]
Out[5]= {20, 10, 5, 2, 1, 0}

In[6]:= NestWhileList[Floor[#/2] &, 20, # > 1 &, 1, Infinity, -1]
Out[6]= {20, 10, 5, 2}

In[7]:= NestWhileList[# + 1 &, 899, !PrimeQ[#] &]
Out[7]= {899, 900, 901, 902, 903, 904, 905, 906, 907}

In[8]:= NestWhileList[Mod[2 #, 19] &, 2, # != 1 &]
Out[8]= {2, 4, 8, 16, 13, 7, 14, 9, 18, 17, 15, 11, 3, 6, 12, 5, 10, 1}

In[9]:= NestWhileList[Mod[5 #, 7] &, 4, Unequal, All]
Out[9]= {4, 6, 2, 3, 1, 5, 4}

In[10]:= NestWhileList[If[EvenQ[#], #/2, (3 # + 1)/2] &, 400, Unequal, All]
Out[10]= {400, 200, 100, 50, 25, 38, 19, 29, 44, 22, 11, 17, 26, 13, 20, 10, 5, 8, 4, 2, 1, 2}

In[11]:= NestWhileList[If[EvenQ[#], #/2, (3 # + 1)/2] &, 400, Unequal, All, Infinity, -1]
Out[11]= {400, 200, 100, 50, 25, 38, 19, 29, 44, 22, 11, 17, 26, 13, 20, 10, 5, 8, 4, 2, 1}
```

### Applications (3)

```mathematica
In[12]:= NestWhileList[#/2 &, 256, EvenQ]
Out[12]= {256, 128, 64, 32, 16, 8, 4, 2, 1}

In[13]:= Length[NestWhileList[If[EvenQ[#], #/2, 3 # + 1] &, 27, # > 1 &]]
Out[13]= 112

In[14]:= NestWhileList[(# + 2/#)/2 &, 1.0, UnsameQ, 2]
Out[14]= {1.0, 1.5, 1.41667, 1.41422, 1.41421, 1.41421, 1.41421}
```

## Implementation notes

`builtin_nestwhilelist` is `nestwhile_impl(res, true)`: same iteration as
`NestWhile` but it returns the full history list `{expr, f[expr], ...}`. It
accepts `(f, expr, test, m, max, n)` with identical semantics — `m` selects how
many recent entries are fed to `test` (integer / `All` / `{mmin,mmax}`, default
`1`), `max` bounds applications, and post-processing `n` appends extra `f`
applications (positive) or trims trailing iterates (negative). The shared
`iter_run` driver runs `nestwhile_step`, which evaluates `test[recent...]` and
halts before the next `apply_unary(f, last)` when the test fails. With
`as_list=true`, `ebuf_finalize` wraps the kept history in a `List`. Unbounded runs
are guarded by `ITER_SAFETY_CAP`; malformed specs return `NULL`.

- `Protected`.
- Results are listed in generation order, including the final element on which `test` yielded a non-`True` value (or the last element produced when `max` iterations were reached).
- If `test[expr]` does not yield `True` initially, the result is just `{expr}`.
- `NestWhileList[f, expr, UnsameQ, 2]` is equivalent to `FixedPointList[f, expr]`.
- `NestWhileList[f, expr, test, All]` is equivalent to `NestWhileList[f, expr, test, {1, Infinity}]`.
- `NestWhileList[f, expr, UnsameQ, All]` continues until a previously-seen value reappears, and the repeat is included as the last element of the list.
- `m` must be a positive integer, `All`, or a 2-element list `{mmin, mmax}` with `1 <= mmin <= mmax` (or `mmax = Infinity`); `max` must be a non-negative integer or `Infinity`; `n` must be an integer. Malformed specs leave `NestWhileList` unevaluated.
- Pure functions (`... &`) are supported for both `f` and `test`.

**Attributes:** `Protected`.

## References

**See also:** [NestWhile](../../functional-programming/NestWhile/), [True](../../control-flow/True/), [Infinity](../../mathematical-constants/Infinity/), [Protected](../../expression-information/Protected/), [All](../../expression-information/All/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_comparisons.c`](https://github.com/stblake/mathilda/blob/main/tests/test_comparisons.c)
- Tests: [`tests/test_compile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile.c)
- Tests: [`tests/test_fixedpointlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fixedpointlist.c)

## Notes & additional examples

### Notes

`NestWhileList[f, expr, test]` is the value-collecting companion of `NestWhile`:
it returns `{expr, f[expr], f[f[expr]], ...}`, continuing while `test` applied to
the most recent result(s) yields `True`. The optional fourth argument sets how
many recent results `test` receives (an integer, `All`, or `{mmin, mmax}`); a
fifth caps applications; a sixth appends `n` extra iterates or drops the last `n`.
With `UnsameQ` and a history of `2` it is equivalent to `FixedPointList`.
