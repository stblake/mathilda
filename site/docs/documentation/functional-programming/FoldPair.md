# FoldPair

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FoldPair[f, y0, list]`**

gives the last element of FoldPairList\[f, y0, list\].

**`FoldPair[f, y0, list, g]`**

the last element of FoldPairList\[f, y0, list, g\].

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Of each pair, the second element is passed on; the first element of the last pair is the result

```mathematica
In[1]:= FoldPair[{p[#1, #2], q[#1, #2]} &, y0, {a, b}]
Out[1]= p[q[y0, a], b]
```

The products 2 and 6 are passed on, and 6 + 4 is the result

```mathematica
In[2]:= FoldPair[{#1 + #2, #1 #2} &, 1, {2, 3, 4}]
Out[2]= 10
```

The first elements of all the pairs

```mathematica
In[3]:= FoldPairList[{#1 + #2, #1 #2} &, 1, {2, 3, 4}]
Out[3]= {3, 5, 10}
```

The last digit of 123

```mathematica
In[4]:= FoldPair[QuotientRemainder, 123, {100, 10, 1}]
Out[4]= 3
```

A fourth argument is applied to the whole last pair: here the remainder

```mathematica
In[5]:= FoldPair[QuotientRemainder, 123, {100, 10}, Last]
Out[5]= 3
```

The pair itself

```mathematica
In[6]:= FoldPair[QuotientRemainder, 123, {100, 10}, Identity]
Out[6]= {2, 3}
```

The state before the last step, and the last element

```mathematica
In[7]:= FoldPair[{{#1, #2}, #1 + #2} &, 0, {5, 6, 7}]
Out[7]= {11, 7}
```

It stays as it is, because f does not give a pair

```mathematica
In[8]:= FoldPair[f, x, {1}]
Out[8]= FoldPair[f, x, {1}]
```

For an empty list there is no last pair, so this stays too

```mathematica
In[9]:= FoldPair[{#1, #2} &, 0, {}]
Out[9]= FoldPair[{#1, #2} &, 0, {}]
```

```mathematica
In[10]:= Attributes[FoldPair]
Out[10]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_foldpair` calls `foldpair_core`, which it shares with `FoldPairList`, with a flag that asks for the last output only. The third argument must be a list. Starting with the state y, the core applies `f[state, element]` for each element, evaluates it, and checks that the value is a list of exactly two elements. The second element becomes the next state. The first one is the output, or `g[{out, next}]` when a function `g` was given. In this form only the output of the last step is kept.

If a value is not a pair the work is discarded and the original call is returned unevaluated. The same happens for an empty list, where there is no last pair. With fewer than three or more than four arguments a message about the argument count is issued.

**Data structures.** Only the current state and the current output are held, so the memory needed does not grow with the list.

**Complexity / limits.** One application of `f` per element, and of `g` if it is given. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FoldPairList](../../functional-programming/FoldPairList/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- The function is called as `f[state, element]` and must give a list `{out, next}`. `next` is the state for the following element.
- `FoldPair[f, y, list]` gives the last `out`, and `FoldPairList` gives all of them. `FoldPair[f, y, list, g]` gives `g[{out, next}]` for the last pair.
- If `f` gives something that is not a list of two elements, the whole call stays unevaluated.
- Attributes: `Protected`.
