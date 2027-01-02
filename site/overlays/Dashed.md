### Worked examples

```mathematica
In[1]:= Dashed  (* a name for a Dashing value *)
In[1]:= Plot[{Sin[x], Sin[x]^2}, {x, 0, 2 Pi}, PlotStyle -> {Blue, Directive[Blue, Dashed]}]  (* same colour, told apart by the pattern *)
In[1]:= Graphics[{Circle[{0, 0}, 1], Dashed, Line[{{-1, 0}, {1, 0}}], Line[{{0, -1}, {0, 1}}]}]  (* construction lines in a diagram *)
In[1]:= ContourPlot[x^2 + y^2 == 1, {x, -1.5, 1.5}, {y, -1.5, 1.5}, PlotPoints -> 20, ContourStyle -> Dashed]  (* a dashed implicit curve *)
```

### Notes

`Dashed` evaluates to `Dashing[{Small, Small}]`: dashes of 4 points with gaps of 4 points. `Dotted` and
`DotDashed` are the other named patterns, and `Dashing` or `AbsoluteDashing` gives any other.
