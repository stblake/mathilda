# Text

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Text[expr, {x,y}]`**

A graphics primitive: expr rendered as text centered at {x,y}.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

An inert primitive: the label and its position

```mathematica
In[1]:= Text["origin", {0, 0}]
Out[1]= Text["origin", {0, 0}]
```

A label centred on a point, drawn to a PDF file

```mathematica
In[2]:= Export["/tmp/mathilda_Text1.pdf", Graphics[{Circle[{0, 0}, 1], Text["centre", {0, 0}]}, AspectRatio -> Automatic]]
Out[2]= "/tmp/mathilda_Text1.pdf"
```

Any expression can be a label; the offset puts it to the right of the point

```mathematica
In[3]:= Export["/tmp/mathilda_Text2.pdf", Graphics[{Point[{0, 0}], Text[x^2 + 1, {0, 0}, {-1.2, 0}]}]]
Out[3]= "/tmp/mathilda_Text2.pdf"
```

Style sets the size and colour

```mathematica
In[4]:= Export["/tmp/mathilda_Text3.pdf", Graphics[{Text[Style["big", 24, Red], {0, 0}], Text["small", {1, 1}]}]]
Out[4]= "/tmp/mathilda_Text3.pdf"
```

A note on a plot

```mathematica
In[5]:= Export["/tmp/mathilda_Text4.pdf", Plot[x^3 - x, {x, -1.5, 1.5}, Epilog -> Text["maximum", {-0.58, 0.6}]]]
Out[5]= "/tmp/mathilda_Text4.pdf"
```

## Implementation notes

**What it is.** `Text` is an inert, protected primitive registered by `register_inert` in
`src/graphics/graphics_init.c`.

**Who reads it.** The PDF writer (`draw_prim` in `src/graphics/graphics_export.c`) turns the content
into characters with `text_string`, which passes anything but strings and numbers to the ordinary
printer. It measures the width with `graphics_helvetica_width`, from the standard Helvetica table, to
centre the label or apply the offset, and reads size and colour from a `Style` wrapper. The window
renderer (`draw_primitive` in `render.c`) centres the label at the point in the current colour.
`gfx_prims_extent` in `graphics_options.c` counts the position, not the width of the label, for the plot
range. `graphics_json.c` skips it.

**Attributes:** `Protected`.

## References

**See also:** [Animate](../../graphics/Animate/), [Manipulate](../../graphics/Manipulate/)

- Source: [`src/graphics/graphics_export.c`](https://github.com/stblake/mathilda/blob/main/src/graphics/graphics_export.c)
- Specification: [`docs/spec/builtins/graphics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/graphics.md)
- Tests: [`tests/test_audit_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphics.c)
- Tests: [`tests/test_graphics.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics.c)
- Tests: [`tests/test_graphics_options.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphics_options.c)
- Tests: [`tests/test_graphplot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graphplot.c)

## Notes & additional examples

### Notes

`Text[expr, {x, y}]` writes `expr` centred at the point. `Text[expr, {x, y}, {dx, dy}]` moves the label: an
offset of `{-1, 0}` places the left edge of the text at the point, `{1, 0}` the right edge, and `{0, -1}` the
bottom edge. Offsets and `Style` are used in PDF output.

A string is written without quotes; any other expression in its usual printed form. Colour directives
before the `Text` colour it. Labels appear in the plot window and in PDF files. The web figures on these
pages do not include them, so the examples write PDF files.
