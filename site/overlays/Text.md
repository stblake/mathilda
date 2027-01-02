### Worked examples

```mathematica
In[1]:= Text["origin", {0, 0}]  (* an inert primitive: the label and its position *)
In[1]:= Export["/tmp/mathilda_Text1.pdf", Graphics[{Circle[{0, 0}, 1], Text["centre", {0, 0}]}, AspectRatio -> Automatic]]  (* a label centred on a point, drawn to a PDF file *)
In[1]:= Export["/tmp/mathilda_Text2.pdf", Graphics[{Point[{0, 0}], Text[x^2 + 1, {0, 0}, {-1.2, 0}]}]]  (* any expression can be a label; the offset puts it to the right of the point *)
In[1]:= Export["/tmp/mathilda_Text3.pdf", Graphics[{Text[Style["big", 24, Red], {0, 0}], Text["small", {1, 1}]}]]  (* Style sets the size and colour *)
In[1]:= Export["/tmp/mathilda_Text4.pdf", Plot[x^3 - x, {x, -1.5, 1.5}, Epilog -> Text["maximum", {-0.58, 0.6}]]]  (* a note on a plot *)
```

### Notes

`Text[expr, {x, y}]` writes `expr` centred at the point. `Text[expr, {x, y}, {dx, dy}]` moves the label: an
offset of `{-1, 0}` places the left edge of the text at the point, `{1, 0}` the right edge, and `{0, -1}` the
bottom edge. Offsets and `Style` are used in PDF output.

A string is written without quotes; any other expression in its usual printed form. Colour directives
before the `Text` colour it. Labels appear in the plot window and in PDF files. The web figures on these
pages do not include them, so the examples write PDF files.
