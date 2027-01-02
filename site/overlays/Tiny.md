### Worked examples

```mathematica
In[1]:= Thin  (* Tiny is the width behind Thin *)
In[1]:= Graphics[{Thickness[Tiny], Line[{{0, 0}, {1, 1}}], Thickness[Large], Line[{{0, 1}, {1, 0}}]}]  (* the thinnest and the widest named line *)
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> Dashing[{Tiny, Tiny}]]  (* very short dashes *)
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, ImageSize -> Tiny]  (* a picture 90 pixels wide *)
```

### Notes

`Tiny` is the smallest of the four size names `Tiny`, `Small`, `Medium`, `Large`. What it measures
depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 0.5 points |
| `PointSize`, `AbsolutePointSize` | diameter 2 points |
| `Dashing`, `AbsoluteDashing` | 2 points |
| `ImageSize` | 90 pixels (notebook and web figures) |
