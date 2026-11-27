### Worked examples

```mathematica
In[1]:= RegionMeasure[Polygon[{{0, 0}, {2, 0}, {0, 3}}]]  (* the area of a triangle *)
```

```mathematica
In[1]:= {RegionMeasure[Disk[{0, 0}, 2]], RegionMeasure[Disk[{0, 0}, {1, 2}]], RegionMeasure[Annulus[]]}  (* a disk, an ellipse and the default annulus *)
```

```mathematica
In[1]:= {RegionMeasure[Line[{{0, 0}, {3, 4}}]], RegionMeasure[Circle[{0, 0}, r]]}  (* one-dimensional regions measure their length *)
```

```mathematica
In[1]:= RegionMeasure[Point[{{0, 0}, {1, 1}, {2, 2}}]]  (* a point set has the counting measure *)
```

```mathematica
In[1]:= RegionMeasure[Line[{{0, 0}, {1, 0}}], 1]  (* the measure in the region's own dimension *)
```

```mathematica
In[1]:= RegionMeasure[Line[{{0, 0}, {1, 0}}], 2]  (* any other dimension is left unevaluated *)
```

### Notes

- The measure is the length of a `Line` or `Circle`, the area of a `Polygon`, `Rectangle`,
  `Triangle`, `Disk` or `Annulus`, and the number of points of a `Point`.
- `RegionMeasure[reg, d]` evaluates only when `d` equals the region's dimension.
- Regions with no measure rule, such as `Ball[]`, stay unevaluated.
- Attributes: `Protected`. See also: `ArcLength`, `Area`, `Perimeter`.
