### Worked examples

```mathematica
In[1]:= Dashed  (* Small is the length behind Dashed *)
In[1]:= Graphics[Table[{Thickness[{Tiny, Small, Medium, Large}[[k]]], Line[{{0, -k}, {1, -k}}]}, {k, 4}]]  (* the four named widths, Small is the second *)
In[1]:= Plot[Cos[x], {x, 0, 2 Pi}, PlotStyle -> Directive[Red, Dashing[{Large, Small}]]]  (* long dashes with small gaps *)
In[1]:= Plot[x^2, {x, -1, 1}, ImageSize -> Small]  (* a picture 180 pixels wide *)
```

### Notes

`Small` is a size name between `Tiny` and `Medium`. What it measures depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 1 point |
| `PointSize`, `AbsolutePointSize` | diameter 3 points |
| `Dashing`, `AbsoluteDashing` | 4 points |
| `ImageSize` | 180 pixels (notebook and web figures) |
