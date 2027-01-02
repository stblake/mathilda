### Worked examples

```mathematica
In[1]:= Graphics[{Opacity[0.4], Red, Disk[{0, 0}, 1], Blue, Disk[{1, 0}, 1]}]  (* the overlap of two translucent disks shows both colours *)
In[1]:= Graphics[{Opacity[0.9], Green, Disk[{0, 0}, 1], Opacity[0.2], Disk[{1.5, 0}, 1]}]  (* a later Opacity replaces the earlier one *)
```

```mathematica
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, Filling -> Axis, FillingStyle -> Opacity[0.7]]  (* a stronger fill under a curve *)
In[1]:= Cases[Plot[Sin[x], {x, 0, Pi}, Filling -> Axis], _Opacity, Infinity]  (* the default fill opacity *)
```

```mathematica
In[1]:= Plot3D[x^2 - y^2, {x, -1, 1}, {y, -1, 1}, PlotStyle -> Opacity[0.5], PlotPoints -> 9, MaxRecursion -> 0]  (* a see-through surface *)
In[1]:= Lighter[RGBColor[1, 0, 0, 0.5], 1/2]  (* an opacity stored inside a colour is kept *)
```

### Notes

`Opacity[a]` sets how solid the following primitives are: 0 is invisible and 1 is opaque.
`Opacity[a, colour]` sets the colour at the same time. Like every directive it lasts until the end of
the list it is in.

An opacity can also be written as the last argument of a colour, as in `RGBColor[1, 0, 0, 0.5]`.
In a PDF export, `Opacity` acts on filled shapes (disks, rectangles and polygons); lines and points stay solid.
