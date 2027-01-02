# VectorQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`VectorQ[expr]`**

gives True if expr is a list, none of whose elements are themselves lists, and gives False otherwise.

**`VectorQ[expr, test]`**

gives True only if test yields True when applied to each of the elements in expr.

**`VectorQ[expr, NumberQ]`**

tests whether expr is a vector of numbers.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A list without sublists

```mathematica
In[1]:= VectorQ[{1, 2, 3}]
Out[1]= True
```

A matrix is not a vector

```mathematica
In[2]:= VectorQ[{{1, 2}, {3, 4}}]
Out[2]= False
```

Elements may be any expressions other than lists

```mathematica
In[3]:= VectorQ[{a, b + c, f[x]}]
Out[3]= True
```

The empty list counts

```mathematica
In[4]:= VectorQ[{}]
Out[4]= True
```

A symbol is not a list

```mathematica
In[5]:= VectorQ[x]
Out[5]= False
```

With a test, each element must pass it

```mathematica
In[6]:= VectorQ[{1, 2.5, Pi}, NumericQ]
Out[6]= True
```

One element fails

```mathematica
In[7]:= VectorQ[{1, 2, x}, NumberQ]
Out[7]= False
```

The test replaces the condition that elements are not lists

```mathematica
In[8]:= VectorQ[{{1, 2}, {3}}, ListQ]
Out[8]= True
```

A sparse array of rank 1

```mathematica
In[9]:= VectorQ[SparseArray[{1 -> 5}, 4]]
Out[9]= True
```

Guarding a definition

```mathematica
In[10]:= norm[v_?VectorQ] := Sqrt[v . v]; {norm[{3, 4}], norm[7]}
Out[10]= {5, norm[7]}
```

## Implementation notes

**Algorithm.** `builtin_vectorq` chooses by the storage of its argument.

- A list: without a test, each element is checked not to be a list. With a test, `test[elem]`
  is evaluated for each element and must be `True`. The loop stops at the first failure.
- A packed list or an `NDArray`: without a test, the answer is whether the rank is 1, read from
  the array header. With a test, the elements are converted and tested one at a time.
- A `SparseArray`: the rank must be 1, and a test is applied by `sp_elements_pass`.
- A `LinkedList`: a snapshot is taken first, so a test that changes the list is harmless.

Anything else gives `False`.

**Complexity / limits.** Constant time for packed and numeric arrays without a test, otherwise
linear in the length. One or two arguments are accepted; other counts stay unevaluated.
Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ListQ](../../expression-information/ListQ/), [MatrixQ](../../expression-information/MatrixQ/), [True](../../control-flow/True/), [List](../../lists-and-iteration/List/)

- Source: [`src/list/listpredicates.c`](https://github.com/stblake/mathilda/blob/main/src/list/listpredicates.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_machine_learning.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_machine_learning.c)

## Notes & additional examples

### Notes

`VectorQ[expr]` gives `True` if `expr` is a list none of whose elements is a list, or a sparse or
numeric array of rank 1. `VectorQ[expr, test]` gives `True` if `expr` is a list and `test` gives
`True` for every element. A test that stays unevaluated counts as failed. For a list of
numbers, `VectorQ[v, NumberQ]` is the usual check before numerical work.
