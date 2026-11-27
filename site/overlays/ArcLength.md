### Worked examples

```mathematica
In[1]:= ArcLength[Line[{{0, 0}, {3, 4}, {3, 5}}]]  (* the sum of segment lengths *)
```

```mathematica
In[1]:= ArcLength[Line[{{0, 0}, {1, 1}, {2, 0}}]]  (* exact coordinates give an exact sum of roots *)
```

```mathematica
In[1]:= pts = Table[{Cos[t], Sin[t]}, {t, 0., 2 Pi, 2 Pi/1000}];  (* a packed machine polyline *)
```

```mathematica
In[1]:= ArcLength[Line[pts]]  (* summed over the doubles directly, close to 2 Pi *)
```

```mathematica
In[1]:= {ArcLength[Circle[{0, 0}, 3]], ArcLength[Circle[{0, 0}, {1, 2}]], ArcLength[Circle[{0, 0}, 2, {0, Pi/3}]]}  (* a circle, an ellipse and an arc *)
```

```mathematica
In[1]:= ArcLength[{t, t^2}, {t, 0, 1}]  (* a parametric curve, integrated exactly *)
```

```mathematica
In[1]:= ArcLength[{Cos[t], Sin[t], t}, {t, 0, 2 Pi}]  (* one turn of a helix in 3D *)
```

```mathematica
In[1]:= ArcLength[t^2, {t, 0, 1.}]  (* the graph of a function; an inexact bound integrates numerically *)
```

```mathematica
In[1]:= ArcLength[Disk[]]  (* a two-dimensional region has no length *)
```

### Notes

- A single function `f[t]` means its graph, so the integrand is `Sqrt[1 + f'(t)^2]`. A list
  `{x1[t], ..., xn[t]}` is a parametric curve in any dimension.
- The parametric forms try `Integrate` first. When it finds no closed form over a numeric
  range, the result is the `NIntegrate` value rather than an inert integral.
- `WorkingPrecision -> p` gives the length to `p` digits.
- `Point` and regions of dimension 2 or more (`Disk`, `Annulus`, `Polygon`, ...) give `Undefined`.
- Attributes: `Protected`. See also: `RegionMeasure`, `Perimeter`, `Area`.
