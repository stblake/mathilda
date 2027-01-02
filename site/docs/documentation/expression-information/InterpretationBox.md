# InterpretationBox

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`InterpretationBox[boxes, expr]`**

is the box form of Interpretation\[e, expr\]: it is displayed as boxes and read as expr.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The boxes show a word, the meaning is a number

```mathematica
In[1]:= ToExpression[InterpretationBox["three", 3]]
Out[1]= 3
```

As a part of a row

```mathematica
In[2]:= MakeExpression[RowBox[{InterpretationBox["three", 3], "+", "x"}]]
Out[2]= HoldComplete[3 + x]
```

The form that Interpretation produces

```mathematica
In[3]:= ToBoxes[Interpretation["three", 3]]
Out[3]= InterpretationBox["\"three\"", 3]
```

The arguments are held

```mathematica
In[4]:= InterpretationBox["a", 1 + 1]
Out[4]= InterpretationBox["a", 1 + 1]
```

The stored expression is not evaluated when it is read

```mathematica
In[5]:= MakeExpression[InterpretationBox["a", 1 + 1]]
Out[5]= HoldComplete[1 + 1]
```

The visible boxes are the first part

```mathematica
In[6]:= InterpretationBox["three", 3][[1]]
Out[6]= "three"
```

Formatted numbers keep their full value in this way

```mathematica
In[7]:= Cases[ToBoxes[PaddedForm[2.5, {5, 2}]], InterpretationBox[_, v_, ___] :> v, Infinity]
Out[7]= {2.5}
```

In a layout of your own

```mathematica
In[8]:= MakeBoxes[big[v_], StandardForm] := InterpretationBox["BIG", big[v]]; ToExpression[ToBoxes[big[10^6]]]
Out[8]= big[1000000]
```

## Implementation notes

**What it is.** A box head. The table in `src/attr.c` gives it the attributes `HoldAllComplete` and `Protected`, so the stored expression is never evaluated by accident.

**Reading.** `read_box` in `src/linear_boxes.c` returns a copy of the second argument and ignores the first. If the stored expression is wrapped in a display head such as
`MatrixForm`, `NumberForm`, `PaddedForm` or `DisplayForm`, the wrapper is removed, so that output can be used in calculations.

**Writing.** `src/boxes.c` creates these boxes for `Interpretation`, for formatted numbers (`number_box`), for some matrix layouts, and for the option
`KeepExpression` of `ToBoxes` and `MakeBoxes`. In the last case a surrounding tag holds a fingerprint, and the stored
expression counts only while the visible boxes are unchanged.

**Display.** The LaTeX writer renders the first argument.

**Attributes:** `HoldAllComplete`, `Protected`.

## References

- Source: [`src/linear_boxes.c`](https://github.com/stblake/mathilda/blob/main/src/linear_boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`InterpretationBox[boxes, expr]` is displayed as `boxes` and read as `expr`. It is the box form of `Interpretation`. Option rules may follow, such as `Editable -> False`.
Use it in a `MakeBoxes` definition when the display does not contain enough information to recover the expression.

The box is data for the display and for the functions that read boxes, `MakeExpression` and `ToExpression`. Evaluating it does nothing.
