# DisplayForm

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`DisplayForm[boxes]`**

in a notebook, displays box expressions such as RowBox\[{"a", "b"}\] as what they describe instead of as code.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A notebook shows a superscript; text output shows the expression

```mathematica
In[1]:= DisplayForm[SuperscriptBox["x", "2"]]
Out[1]= DisplayForm[SuperscriptBox["x", "2"]]
```

The boxes are used as they are, inside a tag

```mathematica
In[2]:= ToBoxes[DisplayForm[SuperscriptBox["x", "2"]]]
Out[2]= TagBox[SuperscriptBox["x", "2"], DisplayForm]
```

The wrapper makes a difference

```mathematica
In[3]:= ToBoxes[SuperscriptBox["x", "2"]] === ToBoxes[DisplayForm[SuperscriptBox["x", "2"]]]
Out[3]= False
```

An argument that is not a box is laid out in the usual way

```mathematica
In[4]:= ToBoxes[DisplayForm[x^2]]
Out[4]= TagBox[SuperscriptBox["x", "2"], DisplayForm]
```

As a part of an expression

```mathematica
In[5]:= ToBoxes[f[DisplayForm[SqrtBox["x"]]]]
Out[5]= RowBox[{"f", "[", TagBox[SqrtBox["x"], DisplayForm], "]"}]
```

Reading the display gives what the boxes mean

```mathematica
In[6]:= MakeExpression[ToBoxes[DisplayForm[FractionBox["a", "b"]]]]
Out[6]= HoldComplete[a/b]
```

To compute with boxes, convert them

```mathematica
In[7]:= ToExpression[FractionBox["6", "3"]]
Out[7]= 2
```

The boxes are the first part

```mathematica
In[8]:= DisplayForm[RowBox[{"a", "b"}]][[1]]
Out[8]= RowBox[{"a", "b"}]
```

## Implementation notes

**Algorithm.** `DisplayForm` has no function of its own; it is a symbol with the attribute `Protected`, and `DisplayForm[boxes]` stays unevaluated. Its
meaning is in the box builder. `function_box` in `src/boxes.c` handles a call with one argument: if the argument is a box expression
(`lb_is_box`), it is copied unchanged, otherwise it is laid out with `walk`. In both cases the result is wrapped in
`TagBox[..., DisplayForm]`.

**Other readers.** The LaTeX writer for notebooks, `src/print_latex.c`, renders the boxes directly. The box reader in `src/linear_boxes.c` removes the tag and
reads the contents, so the displayed formula can be used as input. The text printer does not treat the head specially.

**Complexity / limits.** Constant time for boxes, since they are shared and not copied. The boxes are not checked for correctness.

**Attributes:** `Protected`.

## References

- Source: [`src/boxes.c`](https://github.com/stblake/mathilda/blob/main/src/boxes.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)

## Notes & additional examples

### Notes

`DisplayForm[boxes]` tells a notebook to display boxes as the formula that they describe and not as an expression with heads such as `SuperscriptBox`. Use it to
check boxes that you build by hand. It has no effect on evaluation, and in a text session it is printed as it is.

`RawBoxes` is meant for use in `Format` definitions and adds no tag.
