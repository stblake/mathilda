# RawBoxes

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RawBoxes[boxes]`**

puts boxes into the displayed form of an expression as they are, without converting them.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The boxes appear unchanged in the layout

```mathematica
In[1]:= ToBoxes[RawBoxes[SubscriptBox["x", "1"]]]
Out[1]= SubscriptBox["x", "1"]
```

Inside a larger expression

```mathematica
In[2]:= ToBoxes[y + RawBoxes[SubscriptBox["x", "1"]]]
Out[2]= RowBox[{"y", "+", SubscriptBox["x", "1"]}]
```

Parentheses are added where they are needed

```mathematica
In[3]:= ToBoxes[RawBoxes[RowBox[{"a", "+", "b"}]]^2]
Out[3]= SuperscriptBox[RowBox[{"(", RowBox[{"a", "+", "b"}], ")"}], "2"]
```

The usual place: a Format definition

```mathematica
In[4]:= Format[arrow[x_]] := RawBoxes[OverscriptBox[ToBoxes[x], "→"]]; ToBoxes[arrow[p]]
Out[4]= OverscriptBox["p", "→"]
```

The format is used everywhere

```mathematica
In[5]:= ToBoxes[arrow[p] + arrow[q]]
Out[5]= RowBox[{OverscriptBox["p", "→"], "+", OverscriptBox["q", "→"]}]
```

Read back, the boxes are ordinary input

```mathematica
In[6]:= ToExpression[ToBoxes[RawBoxes[FractionBox["a", "b"]]]]
Out[6]= a/b
```

It is not an operator: during evaluation it stays as it is

```mathematica
In[7]:= RawBoxes["x"] + 1
Out[7]= 1 + RawBoxes["x"]
```

Parts can be taken

```mathematica
In[8]:= RawBoxes[SqrtBox["x"]][[1, 1]]
Out[8]= "x"
```

## Implementation notes

**Algorithm.** `RawBoxes` has no function; it is a symbol with the attribute `Protected`. When `function_box` in `src/boxes.c` meets `RawBoxes[b]`, it returns
`b` itself as the layout of that part. No tag is added.

**Parentheses.** The caller, `walk`, adds parentheses around such a part if its parent needs them: a row inside a product or a power, and a fraction or
superscript as the base of a power. This is the only check that is made; the boxes themselves are not validated.

**Sorting.** In traditional notation, `visible_term` lets a sum sort the part by its visible token when that is a string.

**Other readers.** The LaTeX writer in `src/print_latex.c` renders the contained boxes. The text printer writes the head as it is.

**Complexity / limits.** Constant time, since the boxes are shared.

**Attributes:** `Protected`.

## References

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`RawBoxes[boxes]` stands for boxes that are to be inserted into the display of an expression without conversion. Without it, `ToBoxes` would lay out an expression such as
`SubscriptBox["x", "1"]` as a function call. Use it on the right-hand side of a `Format` definition. To define boxes directly, give a
definition for `MakeBoxes`.

In a text session `RawBoxes` has no special display.
