# TemplateBox

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TemplateBox[{b1, b2, ...}, "tag"]`**

is a box that displays the boxes bi in the layout that tag names.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Some layouts are described by a name and a list of boxes

```mathematica
In[1]:= ToBoxes[Row[{a, b}]]
Out[1]= TemplateBox[{"a", "b"}, "RowDefault"]
```

A builtin template is read as its function

```mathematica
In[2]:= MakeExpression[TemplateBox[{"n", "k"}, "Binomial"]]
Out[2]= HoldComplete[Binomial[n, k]]
```

The same template as output

```mathematica
In[3]:= ToBoxes[Binomial[n, k], TraditionalForm]
Out[3]= FormBox[TemplateBox[{"n", "k"}, "Binomial"], TraditionalForm]
```

The name of a domain is a template without arguments

```mathematica
In[4]:= ToBoxes[Element[x, Reals]]
Out[4]= RowBox[{"x", "∈", TemplateBox[{}, "Reals"]}]
```

An unknown name is read as a function

```mathematica
In[5]:= MakeExpression[TemplateBox[{"x", "y"}, "pair"]]
Out[5]= HoldComplete[pair[x, y]]
```

Unless the meaning is given

```mathematica
In[6]:= MakeExpression[TemplateBox[{"x", "y"}, "pair", InterpretationFunction -> (RowBox[{#1, "+", #2}] &)]]
Out[6]= HoldComplete[x + y]
```

The name is the second part

```mathematica
In[7]:= t = TemplateBox[{"a", "b"}, "pair", DisplayFunction -> (RowBox[{#1, "|", #2}] &)]; t[[2]]
Out[7]= "pair"
```

A layout of your own that can be read back

```mathematica
In[8]:= MakeBoxes[pair[a_, b_], StandardForm] := TemplateBox[{MakeBoxes[a], MakeBoxes[b]}, "pair"]; ToExpression[ToBoxes[pair[1, 2]]]
Out[8]= pair[1, 2]
```

## Implementation notes

**What it is.** A box head with the attribute `Protected`; evaluating it does nothing.

**Writing.** `named_template` in `src/boxes.c` has a table that connects tags with functions and numbers of arguments, and produces these boxes for functions such as
`Binomial` or `Conjugate`. `Row`, limits, inactive sums and integrals, quantities and domain names have cases of their own.

**Reading.** `read_box` in `src/linear_boxes.c` recognises the builtin tags. Any other tag goes to `read_user_template`. If there is an `InterpretationFunction`, the
boxes are substituted for its slots by `box_fill_slots` and the result is read. Otherwise the tag, if it is a valid name, becomes the head of a call. If
neither is possible, the box itself is returned.

**Display.** The LaTeX writer in `src/print_latex.c` expands `DisplayFunction` by the same substitution.

**Limits.** Slots are replaced structurally; code in the functions is never run.

**Attributes:** `Protected`.

## References

- Source: [`src/linear_boxes.c`](https://github.com/stblake/mathilda/blob/main/src/linear_boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Options

| option | meaning |
|---|---|
| `DisplayFunction` | a pure function that gives the boxes to display; `#1`, `#2`, ... are the boxes in the list |
| `InterpretationFunction` | a pure function that gives the boxes to read when the template is used as input |
| `SyntaxForm` | the operator whose precedence the template has in a row |

### Notes

`TemplateBox[{b1, b2, ...}, "tag"]` describes a layout by name. The boxes `bi` are the changeable parts. Builtin tags include `"RowDefault"`,
`"Superscript"`, `"Binomial"`, `"Abs"`, `"Conjugate"`, `"Limit2Arg"` and the names of the number domains. For other tags give the layout with `DisplayFunction`.

The functions in the options are only filled in with the boxes. They are not evaluated, so displaying or reading a box cannot run a program.
