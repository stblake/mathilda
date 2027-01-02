### Worked examples

```mathematica
In[1]:= {Black, Gray, White}  (* the named greys are GrayLevel values *)
In[1]:= Lighter[GrayLevel[0], 1/4]  (* a quarter of the way to white *)
In[1]:= Darker[GrayLevel[1/2]]  (* the default step is one third of the way to black *)
```

```mathematica
In[1]:= Graphics[Table[{GrayLevel[k/8.], Rectangle[{k, 0}, {k + 1, 1}]}, {k, 0, 7}]]  (* a ramp from black to light grey *)
In[1]:= Plot[{Sin[x], Sin[2 x]}, {x, 0, 2 Pi}, PlotStyle -> {GrayLevel[0], GrayLevel[0.6]}]  (* two curves for black and white printing *)
In[1]:= Plot3D[x y, {x, -1, 1}, {y, -1, 1}, PlotPoints -> 9, MaxRecursion -> 0, ColorFunction -> Function[{x, y, z}, GrayLevel[z]]]  (* height shown as brightness *)
```

### Notes

`GrayLevel[g]` is a shade of grey: 0 is black and 1 is white. `GrayLevel[g, a]` adds an opacity
`a` from 0 to 1. It is a directive, so inside a list it colours the primitives after it. The named
colours `Black`, `Gray` and `White` are `GrayLevel[0]`, `GrayLevel[0.5]` and `GrayLevel[1]`.

The value is not clipped or checked when it is written. `Lighter` and `Darker` accept a `GrayLevel`
and return a `GrayLevel`.
