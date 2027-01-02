# Tooltip

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Tooltip[expr, label]`**

displays as expr and shows label when the pointer is over it, in an interface that supports it.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

Prints as written; an interface shows x^2 with a pop-up label

```mathematica
In[1]:= t = Tooltip[x^2, "the square"]
Out[1]= Tooltip[x^2, "the square"]
```

The expression and its label are the two parts

```mathematica
In[2]:= {First[t], Last[t]}
Out[2]= {x^2, "the square"}
```

For display it becomes a TooltipBox

```mathematica
In[3]:= Head[ToBoxes[t][[1]]]
Out[3]= TooltipBox
```

The arguments are evaluated

```mathematica
In[4]:= Tooltip[1 + 1, "two"]
Out[4]= Tooltip[2, "two"]
```

Remove the labels before computing

```mathematica
In[5]:= {Tooltip[1, "one"], Tooltip[2, "two"]} /. Tooltip[v_, _] :> v
Out[5]= {1, 2}
```

## Implementation notes

**What it is.** `Tooltip` is an inert head with the attribute `Protected`, set in the attribute table of
`src/attr.c`. Its description is in `src/info_symbols.c`. It has no evaluation rule.

**Who reads it.** `tooltip_boxes` in `src/boxes.c` formats it: the expression and the label become a
`TooltipBox` inside a `TagBox`, and a string label gets the option `TooltipStyle -> "TextStyling"`. With
one argument the label is the expression again. Arguments after the second must be rules, which are
copied into the box. `src/linear_boxes.c` turns such a box back into a `Tooltip` expression when boxes
are read as input. The graphics renderers do not look at it.

**Attributes:** `Protected`.

## References

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`Tooltip[expr, label]` displays as `expr` and shows `label` when the mouse pointer rests on it. This needs an
interface that supports pop-up labels; the terminal prints the expression as written. With one argument,
the label is the expression itself.

It is only a wrapper for display. It is not removed by arithmetic, and the plot functions do not show it.
