### Worked examples

```mathematica
In[1]:= RevolutionPlot3D[Sin[x], {x, 0, Pi}, RevolutionAxis -> "X", PlotPoints -> 13]  (* turned about the x axis: a closed spindle *)
In[1]:= RevolutionPlot3D[Sin[x], {x, 0, Pi}, RevolutionAxis -> "Z", PlotPoints -> 13]  (* about the z axis, the default: a ring-shaped hill *)
In[1]:= RevolutionPlot3D[{x, 0}, {x, 1, 2}, RevolutionAxis -> {1, 0, 1}, PlotPoints -> 13]  (* any direction vector: a cone about a slanted axis *)
In[1]:= AbsoluteOptions[RevolutionPlot3D[x, {x, 0, 1}, RevolutionAxis -> "X", PlotPoints -> 21], PlotRange]  (* a cone along the x axis *)
```

### Notes

`RevolutionAxis` is an option of `RevolutionPlot3D`: the axis about which the curve is turned. It always passes
through the origin.

- `"X"`, `"Y"` and `"Z"` name the coordinate axes.
- `{a, b, c}` is a direction. Its length does not matter, but it must not be zero.
- The default is `{0, 0, 1}`, the z axis.

Another value gives the message `RevolutionPlot3D::axis`, and the z axis is used. A curve given as
`f` lies in the x-z plane, so turning it about `"Y"` only rotates it within that plane.
