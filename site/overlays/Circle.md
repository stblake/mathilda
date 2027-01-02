### Worked examples

```mathematica
In[1]:= Graphics[Circle[]]  (* centre {0, 0} and radius 1 by default *)
In[1]:= Graphics[{Circle[{0, 0}, 1], Circle[{1, 0}, 1]}]  (* two overlapping circles *)
In[1]:= Graphics[Table[{Hue[r/6.], Circle[{0, 0}, r]}, {r, 1, 5}]]  (* concentric circles, one colour each *)
In[1]:= Graphics[{LightBlue, Disk[{0, 0}, 1], Blue, Thick, Circle[{0, 0}, 1]}]  (* a Disk with its outline *)
In[1]:= AbsoluteOptions[Graphics[Circle[{1, 2}, 3]], PlotRange]  (* the range covers the whole circle *)
```

### Notes

`Circle[{x, y}, r]` draws a circular outline. `Circle[{x, y}]` has radius 1 and `Circle[]` is the unit
circle at the origin. `Thickness`, `Dashing` and colour directives set the style of the line. `Disk` is the
filled form.

Write a radius such as `Sqrt[2]` in decimals, `Sqrt[2.]`: the web figures only read plain numbers.
