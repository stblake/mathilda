# FoldPairList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FoldPairList[f, y0, {a1, ..., an}]`**

gives {x1, ..., xn}, where each step evaluates f\[y\_{i-1}, a\_i\] = {x\_i, y\_i}: x\_i is the output and y\_i the state passed on.

**`FoldPairList[f, y0, list, g]`**

gives g\[{x\_i, y\_i}\] at each step.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Each step gives a pair: an output and the next state

```mathematica
In[1]:= FoldPairList[{p[#1, #2], q[#1, #2]} &, y0, {a, b}]
Out[1]= {p[y0, a], p[q[y0, a], b]}
```

The digits of a number: quotients come out, remainders go on

```mathematica
In[2]:= FoldPairList[QuotientRemainder, 123, {100, 10, 1}]
Out[2]= {1, 2, 3}
```

Paying 287 with coins of these values

```mathematica
In[3]:= FoldPairList[QuotientRemainder, 287, {100, 25, 10, 5, 1}]
Out[3]= {2, 3, 1, 0, 2}
```

A fourth argument chooses what to collect: here the remainders

```mathematica
In[4]:= FoldPairList[QuotientRemainder, 123, {100, 10, 1}, Last]
Out[4]= {23, 3, 0}
```

Or the pairs

```mathematica
In[5]:= FoldPairList[QuotientRemainder, 123, {100, 10, 1}, Identity]
Out[5]= {{1, 23}, {2, 3}, {3, 0}}
```

Running sums

```mathematica
In[6]:= FoldPairList[{#1 + #2, #1 + #2} &, 0, {1, 2, 3, 4}]
Out[6]= {1, 3, 6, 10}
```

Cutting a list into pieces of given lengths

```mathematica
In[7]:= FoldPairList[{Take[#1, #2], Drop[#1, #2]} &, Range[6], {1, 2, 3}]
Out[7]= {{1}, {2, 3}, {4, 5, 6}}
```

A stack: the state is the list of stored elements

```mathematica
In[8]:= FoldPairList[If[#2 === "pop", {Last[#1], Most[#1]}, {Null, Append[#1, #2]}] &, {}, {1, 2, "pop", 3, "pop", "pop"}]
Out[8]= {Null, Null, 2, Null, 3, 1}
```

It stays as it is, because f does not give a pair

```mathematica
In[9]:= FoldPairList[f, x, {1, 2}]
Out[9]= FoldPairList[f, x, {1, 2}]
```

```mathematica
In[10]:= FoldPairList[f, x, {}]
Out[10]= {}

In[11]:= Attributes[FoldPairList]
Out[11]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_foldpairlist` calls `foldpair_core`, which it shares with `FoldPair`. The third argument must be a list. Starting with the state y, the core applies `f[state, element]` for each element, evaluates it, and checks that the value is a list of exactly two elements. The second element becomes the next state. The first one is put into the result, or `g[{out, next}]` if a function `g` was given as the fourth argument.

If a value is not a pair, everything computed so far is discarded and the original call is returned unevaluated. So a function without a definition does not give a half-finished result. An empty list gives an empty list. With fewer than three or more than four arguments a message about the argument count is issued.

**Data structures.** An output array of the length of the input, and the current state.

**Complexity / limits.** One application of `f` per element, and of `g` if it is given. Side effects of `f` are not undone when a later step fails. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FoldPair](../../functional-programming/FoldPair/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- The function is called as `f[state, element]` and must give a list `{out, next}`. `next` is the state for the following element, and the values `out` form the result.
- `FoldPairList[f, y, list, g]` collects `g[{out, next}]`.
- It suits a computation whose output differs from what it has to remember. If the two are the same, `FoldList` is enough.
- The result has as many elements as `list`; the starting state is not part of it.
- Attributes: `Protected`.
