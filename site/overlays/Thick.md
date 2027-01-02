### Worked examples

```mathematica
In[1]:= Thick  (* a name for a Thickness value *)
In[1]:= Graphics[{Line[{{0, 0}, {2, 0}}], Thick, Line[{{0, 1}, {2, 1}}]}]  (* a default line below a thick one *)
In[1]:= Plot[{Sin[x], Sin[x - 1]}, {x, 0, 2 Pi}, PlotStyle -> {Thick, Thin}]  (* emphasis on the first curve *)
In[1]:= Plot[Exp[-x] Cos[5 x], {x, 0, 3}, PlotStyle -> Directive[Thick, Darker[Red]]]  (* combined with a colour *)
```

### Notes

`Thick` evaluates to `Thickness[Large]`, a line 3 points wide. `Thin` is the opposite. For another width
use `Thickness[r]` or `AbsoluteThickness[d]`.
