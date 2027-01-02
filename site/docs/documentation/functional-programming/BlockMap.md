# BlockMap

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BlockMap[f, list, n]`**

applies f to the non-overlapping blocks of length n: Map\[f, Partition\[list, n\]\].

**`BlockMap[f, list, n, d]`**

uses blocks with offset d.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The function gets one block at a time

```mathematica
In[1]:= BlockMap[f, {a, b, c, d, e, g}, 2]
Out[1]= {f[{a, b}], f[{c, d}], f[{e, g}]}
```

```mathematica
In[2]:= BlockMap[Total, Range[12], 3]
Out[2]= {6, 15, 24, 33}
```

The last, incomplete block is dropped

```mathematica
In[3]:= BlockMap[f, Range[7], 3]
Out[3]= {f[{1, 2, 3}], f[{4, 5, 6}]}
```

With the offset 1 the blocks overlap

```mathematica
In[4]:= BlockMap[f, {a, b, c, d}, 2, 1]
Out[4]= {f[{a, b}], f[{b, c}], f[{c, d}]}
```

A moving average

```mathematica
In[5]:= BlockMap[Mean, {1, 4, 2, 8, 5, 9}, 3, 1]
Out[5]= {7/3, 14/3, 5, 22/3}
```

A moving maximum

```mathematica
In[6]:= BlockMap[Max, {3, 1, 4, 1, 5, 9}, 3, 1]
Out[6]= {4, 4, 5, 9}
```

Differences of neighbours

```mathematica
In[7]:= BlockMap[Last[#] - First[#] &, {1, 4, 9, 16, 25}, 2, 1]
Out[7]= {3, 5, 7, 9}
```

Blocks of two rows of a matrix

```mathematica
In[8]:= BlockMap[Total, {{1, 2}, {3, 4}, {5, 6}, {7, 8}}, 2]
Out[8]= {{4, 6}, {12, 14}}
```

The same as Map over Partition

```mathematica
In[9]:= FromDigits /@ Partition[{1, 2, 0, 7, 3, 1}, 2] === BlockMap[FromDigits, {1, 2, 0, 7, 3, 1}, 2]
Out[9]= True
```

```mathematica
In[10]:= BlockMap[f, {}, 2]
Out[10]= {}

In[11]:= Attributes[BlockMap]
Out[11]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_blockmap` takes three or four arguments; with another number it issues a message and stays unevaluated. It builds the call `Partition[list, n]` or `Partition[list, n, d]` and evaluates it. If that does not give a list, because the block size is not a positive integer or `list` has no parts, the whole call stays unevaluated. Otherwise it returns `Map[f, blocks]`, which the evaluator carries out.

All rules about blocks are therefore those of `Partition`: the offset defaults to the block length, incomplete blocks at the end are dropped, and the blocks of a matrix consist of rows. `f` is mapped at the first level of the partition.

**Data structures.** The list of blocks exists in full before `f` is applied for the first time.

**Complexity / limits.** For a list of length L there are about L/d blocks of n elements, so an offset of 1 copies n L elements. For long lists and standard functions `MovingAverage`, `ListConvolve` or `Differences` avoid that. Attributes: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Partition](../../data-structures/Partition/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `BlockMap[f, list, n]` cuts `list` into blocks of `n` elements and gives `{f[block1], f[block2], ...}`. `BlockMap[f, list, n, d]` starts a new block every `d` elements; the default is `d = n`.
- Only complete blocks are used.
- Each block is passed as one list. To pass its elements as separate arguments write `BlockMap[Apply[f, #] &, list, n]`.
- Attributes: `Protected`.
