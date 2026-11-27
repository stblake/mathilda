# SparseArray

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SparseArray[{pos1 -> v1, pos2 -> v2, ...}]`**

gives a sparse array whose elements are zero except the vi at positions posi.

**`SparseArray[list]`**

gives a sparse array version of list.

**`SparseArray[data, {d1, d2, ...}]`**

gives a d1 x d2 x ... sparse array.

**`SparseArray[data, dims, val]`**

takes unspecified elements to be val.

<details>
<summary>Notes</summary>

Rules may be {pos1, pos2, ...} -\> {v1, v2, ...}, a pattern patt -\> v or patt :\> v (every matching position), or Band\[start(, end(, step))\] -\> v (a diagonal, vector or subblocks); the first rule for a position wins. SparseArray\[s\] removes explicit background entries. The result is a raw object in the standard form SparseArray\[Automatic, dims, val, {1, {rowptr, colidx}, vals}\]; Normal gives the dense array, and Listable functions (Plus, Times, Sin, ...) act element-wise. s\["prop"\] gives a property: "NonzeroPositions", "NonzeroValues", "Background", "Density", "RowPointers", "ColumnIndices", "Properties", ...

</details>

## Examples (17)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

```mathematica
In[1]:= s = SparseArray[{{1, 1} -> 1, {2, 3} -> x}, {3, 3}]
Out[1]= SparseArray[<2>, {3, 3}]

In[2]:= InputForm[s]
Out[2]= SparseArray[Automatic, {3, 3}, 0, {1, {{0, 1, 2, 2}, {{1}, {3}}}, {1, x}}]

In[3]:= Normal[s + 1]
Out[3]= {{2, 1, 1}, {1, 1, 1 + x}, {1, 1, 1}}

In[4]:= InputForm[Cos[SparseArray[{1 -> 1.}, 3]]]
Out[4]= SparseArray[Automatic, {3}, 1, {1, {{0, 1}, {{1}}}, {0.5403023058681398}}]

In[5]:= Normal[SparseArray[Band[{1, 2}] -> {p, q}, {3, 3}]]
Out[5]= {{0, p, 0}, {0, 0, q}, {0, 0, 0}}

In[6]:= ArrayRules[s]
Out[6]= {{1, 1} -> 1, {2, 3} -> x, {_, _} -> 0}
```

### Scope (4)

```mathematica
In[7]:= s = SparseArray[{{1, 1} -> 1, {2, 3} -> 2, {3, 2} -> -1, {3, 3} -> 4}, {3, 3}];

In[8]:= {Total[s], Det[s], s . {1, 2, 3}}
Out[8]= {{1, -1, 6}, 2, {1, 6, 10}}

In[9]:= Transpose[s]
Out[9]= SparseArray[<4>, {3, 3}]

In[10]:= {Count[s, 1], MemberQ[s, 2]}
Out[10]= {0, False}
```

### Applications (7)

Stays inert: there is no sparse storage

```mathematica
In[11]:= SparseArray[{1 -> a, 3 -> c, 5 -> e}, 5]
Out[11]= SparseArray[<3>, {5}]
```

Confirming it does not evaluate

```mathematica
In[12]:= Head[SparseArray[{1 -> 5}, 3]]
Out[12]= SparseArray
```

Normal expands to the dense list

```mathematica
In[13]:= Normal[SparseArray[{1 -> a, 3 -> c, 5 -> e}, 5]]
Out[13]= {a, 0, c, 0, e}
```

A 2x2 identity

```mathematica
In[14]:= Normal[SparseArray[{{1, 1} -> 1, {2, 2} -> 1}, {2, 2}]]
Out[14]= {{1, 0}, {0, 1}}
```

Pattern rule: the 3x3 identity

```mathematica
In[15]:= Normal[SparseArray[{i_, i_} -> 1, {3, 3}]]
Out[15]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

A non-zero default

```mathematica
In[16]:= Normal[SparseArray[{2 -> 7}, 4, -1]]
Out[16]= {-1, 7, -1, -1}
```

Band fills a diagonal

```mathematica
In[17]:= Normal[SparseArray[Band[{1, 1}] -> 1, {3, 3}]]
Out[17]= {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}
```

## Implementation notes

**Algorithm.** `SparseArray` is an **inert head** — Mathilda has no sparse storage.
There is no `builtin_sparsearray`: a `SparseArray[rules, dims, default, …]`
specification simply persists unevaluated, and `Head[SparseArray[{1 -> 5}, 3]]` is
`SparseArray`. All the real work lives in `sparse_array_to_dense`, which is reached
*only* through `Normal[SparseArray[…]]` (dispatched in `builtin_normal`,
`src/calculus/series.c`). It allocates one flat row-major buffer of `prod(dims)`
slots, fills it rule by rule (first writer wins), tops the untouched slots up with the
default (`0` unless given), and folds the buffer into nested `List`s. Accepted spec
forms: explicit position rules `{pos -> v}`, `{p1, p2} -> {v1, v2}`, pattern rules
such as `{i_, i_} -> 1` (which visit every slot and so need `dims`), `Band[start] ->
v`, a dense `List`, and the internal CSR form
`SparseArray[Automatic, dims, default, {1, {rowptr, colidx}, vals}]`.

**Data structures.** A transient dense `Dense{rank, dims[32], total, slots}` buffer of
`Expr*` (NULL = not yet written); no compressed/CSR representation is *kept* — the
object remains its symbolic specification. Positions are 1-based with negative
indices resolved from the end (`dense_offset`).

**Complexity / limits.** The `Normal` conversion is O(prod(dims)) in both time and
space, which is the honest cost: because there is no sparse backing store, arithmetic
and linear algebra are **not** accelerated on a `SparseArray` — it must be
`Normal`-ised to a dense array first. `Normal` refuses (leaving the call unevaluated)
above `SA_MAX_ELEMENTS = 2^27` slots or `SA_MAX_RANK = 32`, to avoid a multi-gigabyte
allocation. This is a deliberate, documented limitation.

**Attributes:** `Protected`.

## References

**See also:** [InputForm](../../expression-information/InputForm/), [FullForm](../../expression-information/FullForm/), [Union](../../structural-manipulation/Union/), [ReplaceAll](../../assignment-and-rules/ReplaceAll/), [Quiet](../../control-flow/Quiet/), [Check](../../control-flow/Check/), [Normal](../../data-structures/Normal/), [Length](../../structural-manipulation/Length/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)
- Tests: [`tests/test_audit_graphs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphs.c)

## Notes & additional examples

### Notes

Mathilda has **no sparse storage**: `SparseArray[…]` is an inert symbolic
specification that stays unevaluated at the REPL. To get values out, wrap it in
`Normal`, which builds the dense nested `List` the specification denotes. Because the
object never becomes a compressed buffer, arithmetic and linear algebra are not
accelerated on it — convert with `Normal` first. `Normal` declines (and leaves the
call unevaluated) when the dense array would exceed 2^27 elements or rank 32.
