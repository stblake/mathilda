### Worked examples

```mathematica
In[1]:= {Dashed, Dotted, DotDashed}  (* the named patterns are Dashing values *)
In[1]:= Graphics[{Dashing[0.05], Line[{{0, 0}, {1, 0}}], Dashing[{0.1, 0.02}], Line[{{0, 1}, {1, 1}}]}]  (* equal dashes and gaps, then long dashes with short gaps *)
In[1]:= Graphics[{Dashing[{0.1, 0.02, 0.02, 0.02}], Line[{{0, 0}, {1, 0}}]}]  (* lengths alternate between drawn and blank *)
```

```mathematica
In[1]:= Plot[{Sin[x], Cos[x]}, {x, 0, 2 Pi}, PlotStyle -> {Dashing[{Large, Small}], Dashing[{0, Medium}]}]  (* named sizes; a zero length draws a dot *)
In[1]:= Plot[Sin[x], {x, 0, 2 Pi}, PlotStyle -> Directive[Red, Dashing[{0.03, 0.01}]]]  (* combined with a colour *)
In[1]:= Graphics[{Dashed, Line[{{0, 0}, {1, 0}}], Dashing[{}], Line[{{0, 1}, {1, 1}}]}]  (* an empty list returns to solid lines *)
```

### Notes

`Dashing[{r1, r2, ...}]` draws lines as a dash of length `r1`, a gap of `r2`, and so on, repeated along
the line. Lengths are fractions of the plot width. `Dashing[r]` means `Dashing[{r, r}]`.

- A length 0 draws a dot. `Dashing[{}]` and `Dashing[None]` give a solid line.
- A list of odd length is used twice, so dashes and gaps change places on the second pass.
- `Tiny`, `Small`, `Medium` and `Large` are 2, 4, 7 and 12 points.
- `AbsoluteDashing` gives the lengths in points.
