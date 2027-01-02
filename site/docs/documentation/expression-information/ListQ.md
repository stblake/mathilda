# ListQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ListQ[expr]`**

gives True if expr is a list (head List), False otherwise.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A list

```mathematica
In[1]:= ListQ[{1, 2, 3}]
Out[1]= True
```

The empty list too

```mathematica
In[2]:= ListQ[{}]
Out[2]= True
```

A number is not a list

```mathematica
In[3]:= ListQ[5]
Out[3]= False
```

Another head

```mathematica
In[4]:= ListQ[f[1, 2]]
Out[4]= False
```

The argument is evaluated first

```mathematica
In[5]:= ListQ[Range[5]]
Out[5]= True
```

Elements are not examined; an association is not a list

```mathematica
In[6]:= ListQ /@ {{1, {2}}, a + b, <|a -> 1|>}
Out[6]= {True, False, False}
```

Separate treatment of lists

```mathematica
In[7]:= total[x_?ListQ] := Total[x]; total[x_] := x; {total[{1, 2, 3}], total[7]}
Out[7]= {6, 7}
```

A recursive flatten

```mathematica
In[8]:= flat[x_] := If[ListQ[x], Join @@ (flat /@ x), {x}]; flat[{1, {2, {3, 4}}, 5}]
Out[8]= {1, 2, 3, 4, 5}
```

## Implementation notes

**Algorithm.** `builtin_listq` passes its evaluated argument to the helper `is_listq` and
returns `True` or `False`. The helper accepts a function node whose head is the symbol `List`,
and a packed list, which is one numeric buffer in memory but stands for a `List`. The elements
are never examined.

**Other containers.** An association, a `SparseArray` and a `LinkedList` have heads of their
own and give `False`.

**Complexity / limits.** Constant time, whatever the length. A call without exactly one argument
stays unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [VectorQ](../../expression-information/VectorQ/), [MatrixQ](../../expression-information/MatrixQ/), [True](../../control-flow/True/), [List](../../lists-and-iteration/List/)

- Source: [`src/list/listpredicates.c`](https://github.com/stblake/mathilda/blob/main/src/list/listpredicates.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_adversarial_regressions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_adversarial_regressions.c)
- Tests: [`tests/test_alg_curves_tuitman.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_tuitman.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)

## Notes & additional examples

### Notes

`ListQ[expr]` gives `True` if the head of `expr` is `List`. It does not look at the elements;
use `VectorQ` for a list without sublists and `MatrixQ` for a rectangular list of lists. In a
pattern, `x_List` accepts the same expressions as `x_?ListQ`.
