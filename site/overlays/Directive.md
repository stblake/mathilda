### Worked examples

```mathematica
In[1]:= Directive[Red, Thick]  (* groups styles into one item; named styles are expanded *)
In[1]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Directive[Red, Thick], Directive[Blue, Dashed]}]  (* several styles for each curve *)
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> {Red, Dashed}]  (* without Directive a list is one style per curve: here only Red is used *)
```

```mathematica
In[1]:= Graphics[{Directive[Purple, AbsoluteThickness[4]], Circle[{0, 0}, 1], Line[{{-1, 0}, {1, 0}}]}]  (* applies to every primitive after it *)
In[1]:= Graphics[{{Directive[Red, Thick], Line[{{0, 0}, {1, 1}}]}, Line[{{0, 1}, {1, 0}}]}]  (* the effect ends with the enclosing list *)
In[1]:= ContourPlot[x^2 - y^2, {x, -1, 1}, {y, -1, 1}, Contours -> 5, PlotPoints -> 20, ContourStyle -> Directive[Darker[Green], Dashed]]  (* as a contour style *)
```

### Notes

`Directive[g1, g2, ...]` combines colours, opacity, thickness, dashing and point sizes into a single
style. Its main use is in `PlotStyle`, `ContourStyle`, `MeshStyle` and similar options, where a
list means "one style for each curve", so a style with two parts needs `Directive`.

Later parts win when two parts set the same property.
