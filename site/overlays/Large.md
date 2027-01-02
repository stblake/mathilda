### Worked examples

```mathematica
In[1]:= Thick  (* Large is the width behind Thick *)
In[1]:= Graphics[{Dashing[{Large, Large}], Line[{{0, 0}, {1, 0}}], Dashing[{Small, Large}], Line[{{0, 1}, {1, 1}}]}]  (* 12 point dashes, then short dashes with large gaps *)
In[1]:= Plot[1/(1 + x^2), {x, -4, 4}, PlotStyle -> Thickness[Large]]  (* the same as PlotStyle -> Thick *)
In[1]:= Plot[1/(1 + x^2), {x, -4, 4}, ImageSize -> Large]  (* a picture 576 pixels wide *)
```

### Notes

`Large` is the largest of the four size names. What it measures depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 3 points |
| `PointSize`, `AbsolutePointSize` | diameter 8 points |
| `Dashing`, `AbsoluteDashing` | 12 points |
| `ImageSize` | 576 pixels (notebook and web figures) |
