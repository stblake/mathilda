# Differences

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Differences[list]`**

gives the successive differences of the elements of list.

**`Differences[list, n]`**

gives the n-th differences (length l - n).

**`Differences[list, n, s]`**

takes differences of elements step s apart

**`Differences[list, {n1, n2, ...}]`**

gives the successive n\_k-th differences

**`FoldList[Plus, x, Differences[list]]`**

inverts Differences.

<details>
<summary>Notes</summary>

(length l - n |s|). at level k of a nested list; for a matrix m, Differences\[m, n\] (= Differences\[m, {n, 0}\]) differences successive rows. Differences has the attribute Protected.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (5)

```mathematica
In[1]:= Differences[{a, b, c, d, e}]
Out[1]= {-a + b, -b + c, -c + d, -d + e}

In[2]:= Differences[{a, b, c, d, e}, 2]
Out[2]= {a - 2 b + c, b - 2 c + d, c - 2 d + e}

In[3]:= Differences[{1, 2, 4, 8, 16, 32}, 1, 2]
Out[3]= {3, 6, 12, 24}

In[4]:= Differences[{{a11, a12, a13}, {a21, a22, a23}}, {0, 1}]
Out[4]= {{-a11 + a12, -a12 + a13}, {-a21 + a22, -a22 + a23}}

In[5]:= FoldList[Plus, a, Differences[{a, b, c, d, e}]]
Out[5]= {a, b, c, d, e}
```

### Applications (5)

```mathematica
In[6]:= Differences[{1, 4, 9, 16, 25}]
Out[6]= {3, 5, 7, 9}

In[7]:= Differences[{1, 8, 27, 64, 125, 216}, 3]
Out[7]= {6, 6, 6}

In[8]:= Differences[{a, b, c, d}, 1, 2]
Out[8]= {-a + c, -b + d}

In[9]:= Differences[{{1, 2, 3}, {4, 6, 8}, {9, 12, 15}}]
Out[9]= {{3, 4, 5}, {5, 6, 7}}

In[10]:= FoldList[Plus, 1, Differences[{1, 4, 9, 16, 25}]]
Out[10]= {1, 4, 9, 16, 25}
```

## Implementation notes

`builtin_differences` computes successive differences, keeping the input head. One pass (`diff_once`) emits `elem[i+s] - elem[i]` for step `s` (reversed for negative `s`), each subtraction built as `Subtract` and reduced via `eval_and_free` so integers, rationals, doubles, symbolics, and matrix rows all combine. `Differences[list, n, s]` applies `diff_once` `n` times with step `s` (`diff_n_step`); `Differences[list, {n1, n2, ...}]` applies per-level first differences recursively into each element (`diff_levels`), e.g. for multidimensional arrays. A list no longer than `|s|` yields the empty list. Non-integer or negative `n`, or step `0`, return `NULL`. This is the additive analog of `Ratios` in the same file.

- `Protected`.
- `Differences[list]` gives `{list[[2]] - list[[1]], list[[3]] - list[[2]], ...}`, of length `l - 1`.
- `Differences[list, n]` applies the first-difference operator `n` times, giving length `l - n`. `n` must be a non-negative integer (`n = 0` returns `list` unchanged).
- `Differences[list, n, s]` takes differences of elements step `s` apart, of length `l - n |s|`. The step `s` is a nonzero integer; for `s < 0` the elements are subtracted in the opposite order.
- `Differences[list, {n1, n2, ...}]` gives the successive `nk`-th differences at level `k` of a nested list, and is equivalent to `Differences[Differences[list, n1], {0, n2, ...}]`. Each `nk` must be a non-negative integer.
- Subtraction threads element-wise over sublists via the `Listable` `Plus`/`Times`, so for a matrix `m`, `Differences[m]` (= `Differences[m, 1]` = `Differences[m, {1, 0}]`) differences successive rows within each column, while `Differences[m, {0, 1}]` differences columns within each row.
- The head of the input is preserved. A list shorter than the reduction yields the empty list.
- Works on machine integers, GMP arbitrary-precision integers, machine-precision doubles, and symbolic expressions.
- A step of `-2^63` is handled like any step longer than the list (`Differences[{1, 2, 3}, 1, -2^63]` is `{}`) (audit Differences#1).

**Attributes:** `Protected`.

## References

**See also:** [Accumulate](../../arithmetic/Accumulate/), [Protected](../../expression-information/Protected/), [Listable](../../expression-information/Listable/), [Plus](../../arithmetic/Plus/), [Times](../../arithmetic/Times/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_arithmetic.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_arithmetic.c)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_compiledfunction.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compiledfunction.c)

## Notes & additional examples

### Notes

`Differences[list]` returns the successive first differences. Iterating `n` times
(`Differences[list, n]`) is the discrete analogue of the `n`-th derivative: the
third differences of the cubes `k^3` are the constant `{6, 6, 6}` (since
`Δ^3 k^3 = 3!`). The step form `Differences[list, n, s]` differences elements `s`
apart. For a nested list, `Differences[m]` differences successive rows
element-wise. `FoldList[Plus, x, Differences[list]]` reconstructs the original
list from its first element and its differences, exhibiting `Differences` as the
inverse of the partial-sum (`Accumulate`) operation.
