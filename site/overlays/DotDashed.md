### Worked examples

```mathematica
In[1]:= DotDashed  (* a name for a Dashing value *)
In[1]:= Plot[{Sin[x], Cos[x], Sin[x] Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Dashed, Dotted, DotDashed}]  (* the three named patterns together *)
In[1]:= Graphics[{Rectangle[{0, 0}, {4, 2}], Red, DotDashed, Line[{{-0.5, 1}, {4.5, 1}}]}]  (* the centre line of a drawing *)
In[1]:= Plot[Tanh[x], {x, -3, 3}, PlotStyle -> Directive[DotDashed, Thick, Brown]]  (* with a colour and a width *)
```

### Notes

`DotDashed` evaluates to `Dashing[{0, Small, Small, Small}]`: a dot, a gap, a dash and a gap, with 4
points for each of the last three. It is the usual style for centre lines and for a third curve next to
`Dashed` and `Dotted` ones.
