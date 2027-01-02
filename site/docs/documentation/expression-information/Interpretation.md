# Interpretation

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Interpretation[e, expr]`**

displays as e and stands for expr when it is used as input.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The boxes of the display, together with the value

```mathematica
In[1]:= ToBoxes[Interpretation["about 3", Pi]]
Out[1]= InterpretationBox["\"about 3\"", Pi]
```

Used as input, the displayed text stands for the value

```mathematica
In[2]:= ToExpression[ToBoxes[Interpretation["about 3", Pi]]]
Out[2]= Pi
```

Both arguments are held

```mathematica
In[3]:= Interpretation[a, 1 + 1]
Out[3]= Interpretation[a, 1 + 1]
```

ToBoxes evaluates the display but not the value

```mathematica
In[4]:= ToBoxes[Interpretation[1 + 1, 2 + 2]]
Out[4]= InterpretationBox["2", 2 + 2]
```

MakeBoxes evaluates neither

```mathematica
In[5]:= MakeBoxes[Interpretation[1 + 1, 2 + 2]]
Out[5]= InterpretationBox[RowBox[{"1", "+", "1"}], 2 + 2]
```

Show a subscript for a variable with a plain name

```mathematica
In[6]:= ToBoxes[Interpretation[Subscript[k, B], boltzmann]]
Out[6]= InterpretationBox[SubscriptBox["k", "B"], boltzmann]
```

Show a rounded number without losing digits

```mathematica
In[7]:= With[{v = 2.718281828}, ToExpression[ToBoxes[Interpretation[2.7, v]]]] - 2.7
Out[7]= 0.0182818
```

During evaluation it is not replaced by the value

```mathematica
In[8]:= Interpretation[a, 5] + 1
Out[8]= 1 + Interpretation[a, 5]
```

## Implementation notes

**Algorithm.** `Interpretation` has no function; its attributes `HoldAll` and `Protected` keep both arguments as they are. The box builder gives it its meaning.
`function_box` recognises a call with at least two arguments, where any further ones must be option rules, and calls `interpretation_boxes`. That
function evaluates the display form if the request came from `ToBoxes`, lays it out, and returns `InterpretationBox[boxes, expr]` with the
unevaluated second argument.

**Reading.** `read_box` in `src/linear_boxes.c` answers an `InterpretationBox` with the stored expression and ignores the visible boxes.

**Other readers.** The LaTeX writer for notebooks renders the first argument only. Sums in traditional notation sort the term by its visible form. The text printer has
no special case.

**Complexity / limits.** That of laying out the display form; the value is shared, not copied.

**Attributes:** `HoldAll`, `Protected`.

## References

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`Interpretation[e, expr]` is displayed like `e` in a notebook. When that output is copied into new input, it means `expr`. It is used to give a short or
readable form to a long object. Options can follow the two arguments.

The wrapper has an effect only on display and on reading displayed output. In a text session it is printed as it is, and calculations treat it as an unknown
function. Insert computed values with `With`, because the arguments are held.
