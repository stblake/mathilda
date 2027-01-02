# FullForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FullForm[expr]`**

prints expr as its raw internal tree (heads written before arguments in functional form, no operator or infix sugar).

<details>
<summary>Notes</summary>

FullForm is a wrapper recognised by Print/Out; when an input evaluates to FullForm\[expr\] the wrapper is consumed by the printer and does not appear in the output.

</details>

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Operators are functions

```mathematica
In[1]:= FullForm[a + b]
Out[1]= Plus[a, b]
```

Subtraction and division are stored as Plus, Times and Power

```mathematica
In[2]:= FullForm[x^2 - 1/y]
Out[2]= Plus[Power[x, 2], Times[-1, Power[y, -1]]]
```

Lists and numbers

```mathematica
In[3]:= FullForm[{1, 1/2, 2 + 3 I}]
Out[3]= List[1, Rational[1, 2], Complex[2, 3]]
```

A replacement: the rule is its second argument

```mathematica
In[4]:= FullForm[Hold[x /. a -> b]]
Out[4]= Hold[ReplaceAll[x, Rule[a, b]]]
```

With Hold, see how input is read

```mathematica
In[5]:= FullForm[Hold[f @@ x; y = 3]]
Out[5]= Hold[CompoundExpression[Apply[f, x], Set[y, 3]]]
```

Patterns are ordinary expressions

```mathematica
In[6]:= FullForm[x_Integer /; x > 0]
Out[6]= Condition[Pattern[x, Blank[Integer]], Greater[x, 0]]
```

A pure function

```mathematica
In[7]:= FullForm[#^2 &]
Out[7]= Function[Power[Slot[1], 2]]
```

The full form as a string

```mathematica
In[8]:= ToString[a - b, FullForm]
Out[8]= "Plus[a, Times[-1, b]]"
```

Strings are shown with quotes

```mathematica
In[9]:= FullForm["text"]
Out[9]= "text"
```

It applies to one part of an expression

```mathematica
In[10]:= {FullForm[a + b], a + b}
Out[10]= {Plus[a, b], a + b}
```

## Implementation notes

**Algorithm.** `FullForm[expr]` stays as it is during evaluation: `builtin_fullform` always declines. Its argument is evaluated
like that of any function. The printer `print_standard` in `src/print.c` recognises the head and calls
`expr_print_fullform`, which writes `head[arg, ...]` recursively for every node, without operators,
precedence or display rules. Rational and complex numbers are written with their heads, and strings with
quotes. `expr_to_string_fullform` produces the same text for `ToString[expr, FullForm]` and for the C code.

**Data structures.** None; the text is written while the tree is walked.

**Complexity / limits.** Linear in the size of the expression. `Format` definitions are not used. The output of `FullForm` can be
read back as input. The wrapper remains part of the value if the result is stored, as in `y = FullForm[x]`. Attribute:
`Protected`.

**Attributes:** `Protected`.

## References

**See also:** [DirectedInfinity](../../arithmetic/DirectedInfinity/), [Infinity](../../mathematical-constants/Infinity/), [Inequality](../../comparisons/Inequality/), [Reduce](../../solutions-of-equations/Reduce/), [NMinimize](../../numerical-calculus/NMinimize/)

- Source: [`src/print.c`](https://github.com/stblake/mathilda/blob/main/src/print.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_assoc_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_assoc_ops.c)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_elementary_functions.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_elementary_functions.c)

## Notes & additional examples

### Notes

`FullForm[expr]` is displayed as the tree of heads and arguments in which Mathilda stores `expr`. It explains
why a pattern does not match: `a/b` is `Times[a, Power[b, -1]]` and not a function of two arguments
named `Divide`. The wrapper affects only the display. Use `Head`, `Part` and `Level` to examine the structure in
a program.

`InputForm` shows an expression as it could be typed, with operators.
