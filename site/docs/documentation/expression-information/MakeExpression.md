# MakeExpression

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MakeExpression[boxes, form]`**

reads boxes into HoldComplete\[expr\]. The default is StandardForm. TraditionalForm is also supported.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Read boxes; the result is held

```mathematica
In[1]:= MakeExpression[SuperscriptBox["x", "2"]]
Out[1]= HoldComplete[x^2]
```

A string is one piece of input

```mathematica
In[2]:= MakeExpression["1 + 1"]
Out[2]= HoldComplete[1 + 1]
```

Evaluate it

```mathematica
In[3]:= ReleaseHold[MakeExpression["1 + 1"]]
Out[3]= 2
```

Nested boxes

```mathematica
In[4]:= MakeExpression[FractionBox[RowBox[{"a", "+", "b"}], "c"]]
Out[4]= HoldComplete[(a + b)/c]
```

Parentheses mean multiplication in StandardForm

```mathematica
In[5]:= MakeExpression[RowBox[{"f", "(", "x", ")"}], StandardForm]
Out[5]= HoldComplete[f x]
```

In TraditionalForm they can mean a function call

```mathematica
In[6]:= MakeExpression[RowBox[{"f", "(", "x", ")"}], TraditionalForm]
Out[6]= HoldComplete[f[x]]
```

A list is read element by element

```mathematica
In[7]:= MakeExpression[{"a b", SqrtBox["x"]}]
Out[7]= {HoldComplete[a b], HoldComplete[Sqrt[x]]}
```

The opposite of ToBoxes

```mathematica
In[8]:= MakeExpression[ToBoxes[Sin[x]/x]]
Out[8]= HoldComplete[Sin[x]/x]
```

Incomplete input gives an ErrorBox around the wrong part

```mathematica
In[9]:= MakeExpression[RowBox[{"1", "+"}]]
Out[9]= ErrorBox[ErrorBox[RowBox[{"1", "+"}]]]
```

## Implementation notes

**Algorithm.** `builtin_makeexpression` checks the form, switches on user notation with `notation_set_reading` and calls `lb_read_boxes_checked` in
`src/linear_boxes.c`. The reader `read_box` has a case for each kind of box. Rows are parsed with the operator table of the text parser, so
precedence and grouping are the same as for typed input. Fractions, scripts and roots become `Times`, `Power`, `Sqrt` and so on. An
`InterpretationBox` gives its stored expression, and a `TemplateBox` is read through its tag. Strings go to the text parser.

The result is wrapped in `HoldComplete`. If a part cannot be read, the function returns an `ErrorBox` with the boxes, in which the offending part is
marked with its own `ErrorBox`.

**Limits.** Functions supplied inside boxes are never called; only the substitution of slots in a template is done. Only the two forms named above are
accepted. Attribute: `Listable`.

**Complexity.** About linear in the size of the boxes.

**Attributes:** `Listable`.

## References

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`MakeExpression[boxes]` reads boxes as input and returns `HoldComplete[expr]`, so that nothing is evaluated. The second argument is `StandardForm`, the
default, or `TraditionalForm`; with any other form the call stays unevaluated. Input that cannot be read gives an `ErrorBox`.

`ToExpression[boxes]` reads and evaluates in one step. Notation declared with `Notation` and `InfixNotation` is understood.
