### Worked examples

```mathematica
In[1]:= Hue[0.6]  (* an inert colour: hue 0.6 is blue *)
In[1]:= Lighter[Hue[0.6, 1, 1], 1/2]  (* lighter lowers the saturation *)
In[1]:= Darker[Hue[0.6, 1, 1], 1/2]  (* darker lowers the brightness *)
```

```mathematica
In[1]:= Graphics[Table[{Hue[k/12.], Disk[{Cos[2. Pi k/12], Sin[2. Pi k/12]}, 0.24]}, {k, 0, 11}]]  (* the colour wheel in twelve steps *)
In[1]:= Graphics[Table[{Hue[0.6, s/5., 1], Rectangle[{s, 0}, {s + 1, 1}]}, {s, 0, 5}]]  (* saturation from 0 (white) to 1 *)
In[1]:= Graphics[Table[{Hue[0.1, 1, b/5.], Rectangle[{b, 0}, {b + 1, 1}]}, {b, 0, 5}]]  (* brightness from 0 (black) to 1 *)
```

```mathematica
In[1]:= Plot[Table[Sin[x + k/3], {k, 0, 5}], {x, 0, 2 Pi}, PlotStyle -> Table[Hue[k/6.], {k, 0, 5}]]  (* one hue for each curve of a family *)
In[1]:= ParametricPlot[{Cos[t], Sin[t]}, {t, 0, 2 Pi}, ColorFunction -> Function[{x, y}, Hue[0.7 x]]]  (* hue from the scaled x coordinate *)
```

### Notes

`Hue[h]` runs once around the colour wheel as `h` goes from 0 to 1: 0 is red, 1/3 green, 2/3 blue and
1 red again. Values outside 0 to 1 wrap around. `Hue[h, s, b]` also sets saturation and brightness,
and `Hue[h, s, b, a]` adds an opacity. `Hue[h]` means `Hue[h, 1, 1]`.

Equal steps in hue make distinct categories but not an even lightness scale. For heights, a named ramp
such as `ColorFunction -> "Viridis"` is easier to read.
