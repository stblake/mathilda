# FoldWhileList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FoldWhileList[f, x, list, test]`**

gives the list of the values FoldWhile visits, x first.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The values up to and including the first that fails the test

```mathematica
In[1]:= FoldWhileList[Plus, 0, Range[10], # < 20 &]
Out[1]= {0, 1, 3, 6, 10, 15, 21}
```

With a test that always holds it is FoldList

```mathematica
In[2]:= FoldWhileList[f, x, {a, b, c}, True &]
Out[2]= {x, f[x, a], f[f[x, a], b], f[f[f[x, a], b], c]}
```

Here the list runs out first

```mathematica
In[3]:= FoldWhileList[Plus, 0, {1, 2, 3}, # < 100 &]
Out[3]= {0, 1, 3, 6}
```

The starting value fails already

```mathematica
In[4]:= FoldWhileList[Plus, 50, {1, 2, 3}, # < 20 &]
Out[4]= {50}
```

```mathematica
In[5]:= FoldWhileList[Times, 1, Prime[Range[100]], # < 1000 &]
Out[5]= {1, 2, 6, 30, 210, 2310}

In[6]:= FoldWhileList[StringJoin, "", {"a", "b", "c", "d"}, StringLength[#] < 3 &]
Out[6]= {"", "a", "ab", "abc"}
```

Most removes the value that broke the limit

```mathematica
In[7]:= Most[FoldWhileList[Plus, 0, {3, 1, 4, 1, 5, 9}, # <= 10 &]]
Out[7]= {0, 3, 4, 8, 9}
```

An account until it is overdrawn

```mathematica
In[8]:= balance = FoldWhileList[#1 - #2 &, 100, {30, 45, 50, 10}, # >= 0 &]
Out[8]= {100, 70, 25, -25}
```

```mathematica
In[9]:= Last[balance] === FoldWhile[#1 - #2 &, 100, {30, 45, 50, 10}, # >= 0 &]
Out[9]= True

In[10]:= FoldWhileList[Plus, 0, {}, # < 20 &]
Out[10]= {0}

In[11]:= Attributes[FoldWhileList]
Out[11]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_foldwhilelist` calls `foldwhile_core`, which it shares with `FoldWhile`, with a flag that asks for all the values. It needs exactly four arguments, and the third one must be a list. The result starts with x. Before each step `test[value]` is evaluated for the newest value, and the loop stops unless that gives the symbol `True`. Otherwise `f[value, element]` is evaluated with the next element and appended. The loop also ends when the elements are used up.

The value that made the test fail has been appended by then, so it is the last element of the result. This is also how the two cases can be told apart: if the last element passes the test, the list ran out.

**Data structures.** An array of values with room for one more element than the input list, cut to the number of values reached.

**Complexity / limits.** At most one application of `f` and one of `test` per element of the list. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FoldWhile](../../functional-programming/FoldWhile/), [True](../../control-flow/True/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `FoldWhileList[f, x, list, test]` gives `{x, f[x, e1], f[f[x, e1], e2], ...}` and stops after the first value for which `test` does not give `True`, or when the list runs out.
- The value that fails the test is the last element of the result. Use `Most` to drop it, or `TakeWhile` on the result to keep only the values that pass.
- Attributes: `Protected`.
