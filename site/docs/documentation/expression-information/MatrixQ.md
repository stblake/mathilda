# MatrixQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MatrixQ[expr]`**

gives True if expr is a list of lists that can represent a matrix, and gives False otherwise.

**`MatrixQ[expr, test]`**

gives True only if test yields True when applied to each of the matrix elements in expr.

**`MatrixQ[expr]`**

gives True only if expr is a list and each of its elements is a list of the same length,

**`MatrixQ[expr, NumberQ]`**

tests whether expr is a numerical matrix.

<details>
<summary>Notes</summary>

containing no elements that are themselves lists.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Rows of equal length

```mathematica
In[1]:= MatrixQ[{{1, 2}, {3, 4}}]
Out[1]= True
```

A vector is not a matrix

```mathematica
In[2]:= MatrixQ[{1, 2, 3}]
Out[2]= False
```

Rows of different length

```mathematica
In[3]:= MatrixQ[{{1, 2}, {3}}]
Out[3]= False
```

One row is enough

```mathematica
In[4]:= MatrixQ[{{a, b, c}}]
Out[4]= True
```

A rank-3 array has lists as entries

```mathematica
In[5]:= MatrixQ[{{{1}, {2}}, {{3}, {4}}}]
Out[5]= False
```

With a test, every entry must pass it

```mathematica
In[6]:= MatrixQ[{{1, 2}, {3, x}}, NumberQ]
Out[6]= False
```

An integer matrix

```mathematica
In[7]:= MatrixQ[IdentityMatrix[3], IntegerQ]
Out[7]= True
```

The empty list has no rows

```mathematica
In[8]:= MatrixQ[{}]
Out[8]= False
```

A sparse array of rank 2

```mathematica
In[9]:= MatrixQ[SparseArray[{{1, 1} -> 1}, {3, 3}]]
Out[9]= True
```

Guarding a definition

```mathematica
In[10]:= tr[m_?MatrixQ] := Sum[m[[i, i]], {i, Length[m]}]; {tr[{{1, 2}, {3, 4}}], tr[{1, 2}]}
Out[10]= {5, tr[{1, 2}]}
```

## Implementation notes

**Algorithm.** `builtin_matrixq` chooses by the storage of its argument.

- A list of lists: every row must be a list with as many elements as the first row. Without a
  test no entry may be a list; with a test, `test[entry]` is evaluated and must be `True`. The
  walk goes row by row and stops at the first failure. An empty outer list gives `False`.
- A packed list or an `NDArray`: the rank must be 2. This is read from the array header; a test
  is applied to each element.
- A `SparseArray`: the rank must be 2, and `sp_elements_pass` applies a test.
- Lists and `LinkedList` objects may be mixed as rows; they are read element by element.

**Complexity / limits.** Constant time for packed and numeric arrays without a test, otherwise
proportional to the number of entries. One or two arguments are accepted. Attribute:
`Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ListQ](../../expression-information/ListQ/), [VectorQ](../../expression-information/VectorQ/), [True](../../control-flow/True/), [List](../../lists-and-iteration/List/)

- Source: [`src/list/listpredicates.c`](https://github.com/stblake/mathilda/blob/main/src/list/listpredicates.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_latticereduce.c`](https://github.com/stblake/mathilda/blob/main/tests/test_latticereduce.c)
- Tests: [`tests/test_linkedlist.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist.c)
- Tests: [`tests/test_list.c`](https://github.com/stblake/mathilda/blob/main/tests/test_list.c)

## Notes & additional examples

### Notes

`MatrixQ[expr]` gives `True` if `expr` is a list of lists of equal length whose entries are not
lists, or a sparse or numeric array of rank 2. `MatrixQ[expr, test]` instead requires `test` to
give `True` for each entry. The numbers of rows and columns may differ.
