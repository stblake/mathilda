### Worked examples

```mathematica
In[1]:= Graphics[Line[{{0, 0}, {1, 1}, {2, 0}, {3, 1}}]]  (* straight pieces through the points in order *)
In[1]:= Graphics[{Thick, Red, Line[{{0, 0}, {4, 0}, {4, 3}, {0, 0}}]}]  (* repeat the first point to close the path *)
In[1]:= Graphics[Table[Line[{{k, 0}, {0, 10 - k}}], {k, 0, 10}]]  (* eleven straight lines outline a curve *)
```

```mathematica
In[1]:= Cases[Plot[x, {x, 0, 1}, PlotPoints -> 3, MaxRecursion -> 0], _Line, Infinity]  (* a plotted curve is a Line through its samples *)
In[1]:= Length[Cases[Plot[1/x, {x, -1, 1}], _Line, Infinity]]  (* one Line for each side of the pole *)
In[1]:= Graphics3D[Line[Table[{Cos[t], Sin[t], t/5}, {t, 0., 12., 0.2}]]]  (* a helix in three dimensions *)
```

### Notes

`Line[{p1, p2, ...}]` joins the points in order with straight pieces. In `Graphics3D` each point has three
coordinates. `Thickness`, `Dashing` and colours set its style.

To draw several separate lines, use one `Line` for each. `Polygon` is the filled counterpart and `Arrow`
adds an arrow head at the end.
