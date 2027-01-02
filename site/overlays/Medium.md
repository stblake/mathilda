### Worked examples

```mathematica
In[1]:= Graphics[{Thickness[Medium], Circle[{0, 0}, 1], Dashing[{Medium, Medium}], Circle[{0, 0}, 0.5]}]  (* a 2 point line, then 7 point dashes *)
In[1]:= Plot[Exp[-x^2], {x, -2, 2}, PlotStyle -> Directive[Blue, Thickness[Medium]]]  (* between the default width and Thick *)
In[1]:= Plot[Exp[-x^2], {x, -2, 2}, ImageSize -> Medium]  (* a picture 360 pixels wide *)
In[1]:= Head[Medium]  (* a plain symbol without a value *)
```

### Notes

`Medium` is a size name between `Small` and `Large`. What it measures depends on where it is used:

| used in | size |
|---|---|
| `Thickness`, `AbsoluteThickness` | 2 points |
| `PointSize`, `AbsolutePointSize` | diameter 5 points |
| `Dashing`, `AbsoluteDashing` | 7 points |
| `ImageSize` | 360 pixels (notebook and web figures) |
