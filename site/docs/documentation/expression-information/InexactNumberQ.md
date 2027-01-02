# InexactNumberQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InexactNumberQ[expr]`**

gives True if expr is an inexact number, False otherwise.

<details>
<summary>Notes</summary>

Inexact numbers are machine reals, arbitrary-precision (MPFR) reals, and Complex numbers with an inexact part. The complement of ExactNumberQ among numbers.

</details>

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A machine number is approximate

```mathematica
In[1]:= InexactNumberQ[1.5]
Out[1]= True
```

So is an arbitrary-precision number

```mathematica
In[2]:= InexactNumberQ[N[Pi, 30]]
Out[2]= True
```

A rational number is exact

```mathematica
In[3]:= InexactNumberQ[1/3]
Out[3]= False
```

One approximate part is enough

```mathematica
In[4]:= InexactNumberQ[2. + 3 I]
Out[4]= True
```

Both parts are exact

```mathematica
In[5]:= InexactNumberQ[2 + 3 I]
Out[5]= False
```

Exact, and a symbol rather than a number

```mathematica
In[6]:= InexactNumberQ[Pi]
Out[6]= False
```

A product with a symbol is not a number

```mathematica
In[7]:= InexactNumberQ[1.5 x]
Out[7]= False
```

Does an expression contain only exact numbers?

```mathematica
In[8]:= FreeQ[{1, 2/3, 0.5 x}, _?InexactNumberQ]
Out[8]= False
```

Opposites for numbers, both False otherwise

```mathematica
In[9]:= {InexactNumberQ[#], ExactNumberQ[#]} & /@ {2, 2., x}
Out[9]= {{False, True}, {True, False}, {False, False}}
```

## Implementation notes

**Algorithm.** `builtin_inexactnumberq` calls `core_is_inexact_number` on its evaluated
argument:

- a machine real gives `True`;
- an MPFR real gives `True`;
- `Complex[re, im]` gives `True` if it is a genuine number (`core_is_number_node`) and at
  least one of the parts is inexact;
- anything else gives `False`.

The objects `Overflow[]` and `Underflow[]`, which stand for approximate results outside the
number range, are also accepted (`numeric_is_range_surrogate`).

**Complexity / limits.** Constant time: only the two parts of a complex number are visited,
and a symbolic expression is rejected at its head. A call without exactly one argument stays
unevaluated. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_numeric_tower_review.c`](https://github.com/stblake/mathilda/blob/main/tests/test_numeric_tower_review.c)

## Notes & additional examples

### Notes

`InexactNumberQ[expr]` gives `True` if `expr` is a number with at least one approximate part.
Exact numbers and everything that is not an explicit number give `False`. For numbers it is
the opposite of `ExactNumberQ`. The related test `MachineNumberQ` accepts only machine
numbers.
