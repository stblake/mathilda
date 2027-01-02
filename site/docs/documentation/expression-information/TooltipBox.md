# TooltipBox

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TooltipBox[boxes, label]`**

is the box form of Tooltip\[expr, label\].

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The box that Tooltip produces, with a tag

```mathematica
In[1]:= ToBoxes[Tooltip[x, y]]
Out[1]= TagBox[TooltipBox["x", "y"], Annotation[#1, y, "Tooltip"] &]
```

Reading the box gives Tooltip again

```mathematica
In[2]:= MakeExpression[TooltipBox["x", "\"length in metres\""]]
Out[2]= HoldComplete[Tooltip[x, "length in metres"]]
```

A label equal to the content is left out

```mathematica
In[3]:= MakeExpression[TooltipBox["x", "x"]]
Out[3]= HoldComplete[Tooltip[x]]
```

The content can be any boxes

```mathematica
In[4]:= MakeExpression[TooltipBox[SuperscriptBox["x", "2"], "\"square\""]]
Out[4]= HoldComplete[Tooltip[x^2, "square"]]
```

The label is the second part

```mathematica
In[5]:= TooltipBox["x", "\"label\""][[2]]
Out[5]= "\"label\""
```

Collect the labels in a layout

```mathematica
In[6]:= Cases[ToBoxes[{Tooltip[a, 1], Tooltip[b, 2]}], TooltipBox[c_, l_, ___] :> (c -> l), Infinity]
Out[6]= {"a" -> "1", "b" -> "2"}
```

In a layout of your own

```mathematica
In[7]:= MakeBoxes[q[v_], StandardForm] := TooltipBox[MakeBoxes[v], "\"a quantity\""]; ToBoxes[q[x^2]]
Out[7]= TooltipBox[SuperscriptBox["x", "2"], "\"a quantity\""]
```

## Implementation notes

**What it is.** A box head with the attribute `Protected`; evaluating it does nothing.

**Writing.** `tooltip_boxes` in `src/boxes.c` builds the box for `Tooltip[expr, label, opts]`. The expression and the label are laid out, and the box is wrapped in a `TagBox` whose tag is a
function with the head `Annotation` that keeps the original label. `Tooltip[expr]` uses the expression as its own label. A label that is a
string adds the option `TooltipStyle`.

**Reading.** `read_tooltip` in `src/linear_boxes.c` reads the content and the label and returns `Tooltip[expr, label]`, or `Tooltip[expr]` if the two boxes are equal. Options are
kept. Arguments after the second that are not rules make the box unreadable.

**Display.** The LaTeX writer renders the content and ignores the label.

**Attributes:** `Protected`.

## References

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`TooltipBox[boxes, label]` is displayed as `boxes`; an interface that supports it shows `label` while the pointer is over them. It is the box form of
`Tooltip[expr, label]`. Both parts are boxes, so a label that is a text has quotes inside the string. Option rules such as
`TooltipStyle -> "TextStyling"` may follow; `ToBoxes` adds this one for text labels.
