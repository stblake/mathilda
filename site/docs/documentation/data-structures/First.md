# First

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`First[expr]`**

gives the first element of expr.

**`First[expr, def]`**

gives the first element if there is one, and def otherwise.

## Examples (14)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= First[<|"a" -> 10, "b" -> 20|>] In[1b]:= First[<||>, 0] Out[1b]= 0
Out[1]= $Failed

In[2]:= Rest[<|"a" -> 10, "b" -> 20, "c" -> 30|>]
Out[2]= <|"b" -> 20, "c" -> 30|>

In[3]:= Take[<|"a" -> 1, "b" -> 2, "c" -> 3|>, 2]
Out[3]= <|"a" -> 1, "b" -> 2|>
```

### Applications (11)

```mathematica
In[4]:= First[{a, b, c}]
Out[4]= a
```

Works on any expression with arguments

```mathematica
In[5]:= First[a + b + c]
Out[5]= a
```

The first row of a matrix

```mathematica
In[6]:= First[{{1, 2}, {3, 4}}]
Out[6]= {1, 2}
```

The first value of an association

```mathematica
In[7]:= First[<|"x" -> 10, "y" -> 20|>]
Out[7]= 10
```

A default for an empty list

```mathematica
In[8]:= First[{}, "none"]
Out[8]= "none"
```

Without a default the call stays as it is, with a message

```mathematica
In[9]:= Quiet[First[{}]]
Out[9]= First[{}]
```

The first solution

```mathematica
In[10]:= First[Solve[x^2 == 4, x]]
Out[10]= {x -> -2}
```

```mathematica
In[11]:= x /. First[Solve[x^2 == 4, x]]
Out[11]= -2
```

The first column

```mathematica
In[12]:= Map[First, {{1, a}, {2, b}, {3, c}}]
Out[12]= {1, 2, 3}
```

Numeric arrays too

```mathematica
In[13]:= First[NDArray[{2.5, 3.5}]]
Out[13]= 2.5
```

```mathematica
In[14]:= First[Sort[{5, 2, 9}]] == Min[{5, 2, 9}]
Out[14]= True
```

## Implementation notes

**Algorithm.** `builtin_first` looks at the kind of its argument.

- An ordinary expression: the first argument is returned. If the expression is an association, its first entry is a rule and the right-hand side of it is returned (`first_last_element`).
- A packed array or `NDArray`: `ndstruct_head_tail` reads the first element from the buffer, or the first row when the array has more than one dimension.
- A linked list: `ll_first_last` returns the first element without walking through the list.
- An atom or an expression without arguments: the second argument if there is one. Otherwise `first_last_empty` gives the message `normal` or `nofirst`, and the call stays unevaluated. Rational and complex numbers count as atoms.

**Data structures.** None. The element is shared with the original by reference count, not copied.

**Complexity / limits.** Constant time for lists of any length; the first row of an array costs one copy of that row. The call does not hold its argument, so the whole of `expr` is evaluated first. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Last](../../data-structures/Last/), [Rest](../../data-structures/Rest/), [Most](../../data-structures/Most/), [Take](../../data-structures/Take/), [Drop](../../data-structures/Drop/)

- Source: [`src/part.c`](https://github.com/stblake/mathilda/blob/main/src/part.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)

## Notes & additional examples

### Notes

- `First[expr]` is the first element of any expression that has arguments, the same as `expr[[1]]`. For an association it is the first value, not the rule.
- `First[expr, default]` gives `default` when there is no first element. Without a default an empty expression gives the message `First::nofirst` and an atom gives `First::normal`.
- See also `Last`, `Rest`, `Most`, `Part`, `Take`.
