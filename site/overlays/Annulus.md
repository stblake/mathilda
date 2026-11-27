### Worked examples

```mathematica
In[1]:= Annulus[]  (* the default unit annulus with inner radius 1/2 *)
```

```mathematica
In[1]:= {Area[Annulus[{0, 0}, {1, 2}]], Area[Annulus[{0, 0}, {r1, r2}]]}  (* the area is Pi (rout^2 - rin^2), exact or symbolic *)
```

```mathematica
In[1]:= {Area[Annulus[{0, 0}, {1, 2}, {0, Pi/2}]], Perimeter[Annulus[{0, 0}, {1, 2}, {0, Pi/2}]]}  (* a quarter sector: two arcs plus two radial edges *)
```

```mathematica
In[1]:= RegionCentroid[Annulus[{0, 0}, {1, 2}, {0, Pi}]]  (* the centroid of a half annulus lies on its axis of symmetry *)
```

```mathematica
In[1]:= RegionMember[Annulus[], {x, y}]  (* a symbolic point gives the membership condition *)
```

```mathematica
In[1]:= RegionMember[Annulus[{0, 0}, {1, 2}, {0, Pi/2}], {-1.5, 0}]  (* the radius is in range, but the angle is outside the sector *)
```

```mathematica
In[1]:= {Area[Annulus[{0, 0}, {2, 1}]], Area[Annulus[{0, 0}, {1, 2}, {0, 4 Pi}]]}  (* radii out of order are sorted, and a span past a full turn counts once *)
```

### Notes

- `Annulus[c, {rin, rout}]` is the closed planar annulus, and `Annulus[c, {rin, rout}, {t1, t2}]`
  is the annular sector. `Annulus[]` and `Annulus[c]` use the radii `{1/2, 1}`.
- `Area`, `RegionMeasure`, `Perimeter`, `RegionCentroid` and `RegionMember` all accept it.
  `ArcLength` of an annulus is `Undefined`, because it is two-dimensional.
- The span of a sector is `|t2 - t1|`, capped at `2 Pi` when it is numeric, so a measure is
  never negative.
- Attributes: `Protected`.
- See also: `Disk`, `Circle`, `RegionMeasure`.
