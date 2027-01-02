### Worked examples

```mathematica
In[1]:= Plot[x^3, {x, -2, 2}, PlotRange -> {-1, 1}]  (* a range for y *)
In[1]:= Plot[x^3, {x, -2, 2}, PlotRange -> {{0, 2}, {0, 8}}]  (* ranges for x and y *)
In[1]:= Plot[1/x, {x, -1, 1}, PlotRange -> 5]  (* a single number s means -s to s *)
```

```mathematica
In[1]:= AbsoluteOptions[Plot[1/x^2, {x, -1, 1}], PlotRange][[1, 2, 2, 2]] < 1000  (* Automatic cuts off the spike at a pole *)
In[1]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}, PlotRange -> {Automatic, {0, 10}}], PlotRange]  (* Automatic for one axis *)
In[1]:= AbsoluteOptions[Plot[x^2, {x, 0, 2}, PlotRange -> 3], PlotRange]  (* the numbers behind PlotRange -> 3 *)
In[1]:= AbsoluteOptions[Graphics[Disk[{1, 1}, 2]], PlotRange]  (* by default a drawing shows everything *)
```

```mathematica
In[1]:= Plot3D[x^2 + y^2, {x, -2, 2}, {y, -2, 2}, PlotRange -> {0, 2}, PlotPoints -> 13, MaxRecursion -> 0]  (* a range for the height of a surface *)
In[1]:= Graphics[{Line[{{0, 0}, {1, 1}}], Line[{{0, 1}, {1, 0}}]}, PlotRange -> {{-1, 2}, {-1, 2}}]  (* a margin around a drawing *)
```

### Notes

`PlotRange` is an option of the graphics functions. It accepts:

- `All`: show everything.
- `Automatic`: show everything except extreme spikes, such as the values next to a pole.
- a number `s`: from `-s` to `s` on the last axis.
- `{min, max}`: the range of the last axis, y in the plane and z in space.
- `{xrange, yrange}`, or three ranges in space, each `All`, `Automatic`, a number or a `{min, max}` pair.

A value of another form gives the message `General::prng` and is ignored. `AbsoluteOptions[g, PlotRange]`
shows the numbers in use, and `PlotRangePadding` controls the margin around them.
