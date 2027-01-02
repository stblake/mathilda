### Worked examples

```mathematica
In[1]:= Graphics[{AbsoluteDashing[{10, 5}], Line[{{0, 0}, {1, 0}}]}]  (* 10 point dashes with 5 point gaps *)
In[1]:= Graphics[Table[{AbsoluteDashing[{2 k, 4}], Line[{{0, k}, {1, k}}]}, {k, 1, 6}]]  (* dashes of growing length *)
In[1]:= Plot[{Sin[x], Sin[2 x]}, {x, 0, 2 Pi}, PlotStyle -> {AbsoluteDashing[{12, 4, 2, 4}], AbsoluteDashing[{0, 6}]}]  (* dash-dot and dotted curves *)
In[1]:= Plot[Cos[x], {x, 0, 2 Pi}, PlotStyle -> Directive[Purple, Thick, AbsoluteDashing[8]]]  (* a single number is used for dash and gap *)
```

### Notes

`AbsoluteDashing[{d1, d2, ...}]` is `Dashing` with the lengths given in points (1/72 inch), so the
pattern does not change with the size of the plot. `AbsoluteDashing[d]` means `{d, d}`, a length 0
draws a dot, and an empty list gives a solid line.
