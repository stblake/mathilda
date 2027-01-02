# Last

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Last[expr]`**

gives the last element of expr.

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
In[4]:= Last[{a, b, c}]
Out[4]= c
```

The exponent, since this is Power[x, 2]

```mathematica
In[5]:= Last[x^2]
Out[5]= 2
```

The last row of a matrix

```mathematica
In[6]:= Last[{{1, 2}, {3, 4}}]
Out[6]= {3, 4}
```

The last value of an association

```mathematica
In[7]:= Last[<|"x" -> 10, "y" -> 20|>]
Out[7]= 20
```

The right-hand side of a rule

```mathematica
In[8]:= Last[a -> b]
Out[8]= b
```

A default for an empty list

```mathematica
In[9]:= Last[{}, 0]
Out[9]= 0
```

Without a default the call stays as it is, with a message

```mathematica
In[10]:= Quiet[Last[{}]]
Out[10]= Last[{}]
```

```mathematica
In[11]:= Last[Divisors[360], 1]
Out[11]= 360
```

The final step of an iteration

```mathematica
In[12]:= Last[NestList[(# + 2/#)/2 &, 1, 4]]
Out[12]= 665857/470832
```

The largest prime factor and its exponent

```mathematica
In[13]:= Last[FactorInteger[13195]]
Out[13]= {29, 1}
```

```mathematica
In[14]:= Last[NDArray[{{1., 2.}, {3., 4.}}]]
Out[14]= NDArray[{3.0, 4.0}]
```

## Implementation notes

**Algorithm.** `builtin_last` is the mirror image of `First`. An ordinary expression gives its last argument; an association gives the value of its last entry (`first_last_element`). For a packed array or `NDArray`, `ndstruct_head_tail` reads the last element, or the last row of a higher-dimensional array, from the buffer. A linked list returns its last element through `ll_first_last`, without walking through the list.

An atom or an expression without arguments gives the second argument if there is one. Otherwise `first_last_empty` gives the message `normal` or `nolast` and the call stays unevaluated. Rational and complex numbers count as atoms, so `Last[2/3]` is not 3.

**Data structures.** None. Arguments are stored in an array, so the last one is found by its index, and it is shared with the original by reference count.

**Complexity / limits.** Constant time for any length; the last row of an array costs one copy of that row. The elements are taken in stored order: `Last[a + b]` is the last term in the canonical order of `Plus`, not as it was typed. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [First](../../data-structures/First/), [Rest](../../data-structures/Rest/), [Most](../../data-structures/Most/), [Take](../../data-structures/Take/), [Drop](../../data-structures/Drop/)

- Source: [`src/part.c`](https://github.com/stblake/mathilda/blob/main/src/part.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_assoc_read.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_read.c)
- Tests: [`tests/test_association.c`](https://github.com/stblake/mathilda/blob/main/tests/test_association.c)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_audit_functional_programming.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_functional_programming.c)

## Notes & additional examples

### Notes

- `Last[expr]` is the final element of any expression that has arguments, the same as `expr[[-1]]`. For an association it is the last value, not the rule.
- `Last[expr, default]` gives `default` when there is no last element. Without a default an empty expression gives the message `Last::nolast` and an atom gives `Last::normal`.
- See also `First`, `Most`, `Rest`, `Part`, `Take`.
