### Worked examples

```mathematica
In[1]:= Lighter[Red]  (* one third of the way to white *)
In[1]:= Lighter[RGBColor[1, 0, 0]] === Lighter[Red]  (* a named colour is an RGBColor *)
In[1]:= Lighter[Red, 1/2]  (* choose the fraction *)
In[1]:= {Lighter[Blue, 0], Lighter[Blue, 1]}  (* the two ends: unchanged, and white *)
```

```mathematica
In[1]:= Lighter[GrayLevel[1/4], 1/3]  (* grey stays grey: 1/4 + 1/3 (1 - 1/4) *)
In[1]:= Lighter[Hue[1/3, 1, 1/2], 1/2]  (* saturation goes to 0, brightness to 1 *)
In[1]:= Lighter[RGBColor[1, 0, 0, 1/4], 1/2]  (* the opacity is not changed *)
In[1]:= Lighter[{Red, Green, Blue}, 1/2]  (* a list of colours *)
```

```mathematica
In[1]:= Lighter[Red, 3/2]  (* a fraction outside 0 to 1 stays unevaluated *)
In[1]:= Graphics[Table[{Lighter[Blue, k/6.], Rectangle[{k, 0}, {k + 1, 1}]}, {k, 0, 5}]]  (* tints of one colour *)
In[1]:= Plot[{Sin[x], Sin[x]/2}, {x, 0, 2 Pi}, PlotStyle -> {Red, Lighter[Red, 0.6]}]  (* a related colour for a related curve *)
```

### Notes

`Lighter[c]` blends the colour `c` with white, and `Lighter[c, f]` sets the share `f` of white, a real
number from 0 to 1 (default 1/3). It works on `RGBColor`, `GrayLevel`, `Hue` and `CMYKColor`, returns
the same kind of colour, and maps over lists.

Exact channels with an exact fraction give exact results. One inexact number makes the whole colour
numeric. `Darker` is the same operation towards black.
