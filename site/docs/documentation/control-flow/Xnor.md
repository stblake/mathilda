# Xnor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Xnor[e1, e2, ...]`**

is the logical XNOR function, Not\[Xor\[e1, e2, ...\]\]: True when an even number of the ei are True. Literals fold; Xnor\[e\] is !e; Xnor\[\] is True.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

With two arguments: True when they agree

```mathematica
In[1]:= {Xnor[True, True], Xnor[True, False], Xnor[False, False]}
Out[1]= {True, False, True}
```

The truth table, from True, True to False, False

```mathematica
In[2]:= BooleanTable[Xnor[a, b], {a, b}]
Out[2]= {True, False, False, True}
```

With more arguments: True when an even number of them are True

```mathematica
In[3]:= {Xnor[True, True, True], Xnor[True, True, False]}
Out[3]= {False, True}
```

A False is dropped; a True turns the rest into Xor

```mathematica
In[4]:= {Xnor[a, False, b], Xnor[a, True, b]}
Out[4]= {Xnor[a, b], Xor[a, b]}
```

Two equal arguments cancel, which leaves the negation of b

```mathematica
In[5]:= Xnor[a, b, a]
Out[5]= !b
```

```mathematica
In[6]:= {Xnor[], Xnor[a]}
Out[6]= {True, !a}
```

For two arguments it is the same as Equivalent

```mathematica
In[7]:= TautologyQ[Equivalent[Xnor[p, q], Equivalent[p, q]]]
Out[7]= True
```

For three arguments it is not

```mathematica
In[8]:= BooleanTable[{Xnor[p, q, r], Equivalent[p, q, r]}, {p, q, r}]
Out[8]= {{False, True}, {True, False}, {True, False}, {False, False}, {True, False}, {False, False}, {False, False}, {True, True}}
```

```mathematica
In[9]:= BooleanMinimize[Xnor[a, b]]
Out[9]= a && b || !a && !b
```

A parity check

```mathematica
In[10]:= evenParity[bits_] := Xnor @@ Thread[bits == 1]; evenParity /@ {{1, 0, 1}, {1, 1, 1}}
Out[10]= {True, False}
```

```mathematica
In[11]:= Attributes[Xnor]
Out[11]= {Orderless, Protected}
```

## Implementation notes

**Algorithm.** `builtin_xnor` scans its evaluated arguments once and keeps a parity bit. A literal `True` flips the bit and is dropped; a literal `False` is dropped. Any other argument is compared with those kept so far: an equal one (`expr_eq`) cancels against it, because two equal terms never change the parity.

What is left decides the result. With no argument left it is `True` for an even number of `True` literals and `False` for an odd number. With one argument `e` left it is `!e` for even parity and `e` for odd. With more left, and something dropped or cancelled, the call is rebuilt as `Xnor` of the rest for even parity and as `Xor` of the rest for odd. If nothing changed the call stays unevaluated.

**Data structures.** A temporary array of pointers to the kept arguments; a cancelled entry is set to `NULL`.

**Complexity / limits.** Quadratic in the number of symbolic arguments because of the search for equal ones. Cancelling is structural: `a && b` and `b && a` are not recognised as equal. Attributes: `Orderless`, `Protected`.

**Attributes:** `Orderless`, `Protected`.

## References

**See also:** [Nand](../../control-flow/Nand/), [Nor](../../control-flow/Nor/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `Xnor[e1, e2, ...]` is `Not[Xor[e1, e2, ...]]`.
- `Equivalent[e1, e2, ...]` is `True` when all arguments have the same value, which is a different question once there are three or more.
- Attributes: `Orderless`, `Protected`.
