### Worked examples

```mathematica
In[1]:= Dotted  (* a name for a Dashing value *)
In[1]:= Plot[{Exp[-x], 0.37}, {x, 0, 3}, PlotStyle -> {Blue, Directive[Gray, Dotted]}]  (* a dotted reference level *)
In[1]:= Graphics[{Dotted, Thick, Circle[{0, 0}, 1]}]  (* round dots as wide as the line *)
In[1]:= ParametricPlot[{Cos[t], Sin[2 t]}, {t, 0, 2 Pi}, PlotStyle -> Directive[Dotted, Red]]  (* a dotted parametric curve *)
```

### Notes

`Dotted` evaluates to `Dashing[{0, Small}]`: dashes of length 0, which are drawn as dots, 4 points
apart. The size of a dot is the line thickness, so add `Thick` for larger dots.
