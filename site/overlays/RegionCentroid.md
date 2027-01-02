### Worked examples

```mathematica
In[1]:= RegionCentroid[Polygon[{{0, 0}, {1, 0}, {0, 1}}]]  (* The centroid of a right triangle; exact input gives an exact result *)
In[2]:= RegionCentroid[Polygon[{{0, 0}, {4, 0}, {4, 4}, {2, 1}, {0, 4}}]]  (* A polygon that is not convex, weighted by area *)
In[3]:= RegionCentroid[Polygon[{{0., 0.}, {1., 0.}, {0., 1.}}]]  (* Approximate coordinates give an approximate result *)
In[4]:= RegionCentroid[Rectangle[{0, 0}, {2, 4}]]  (* Other region heads *)
In[5]:= RegionCentroid[Disk[{0, 0}, 1, {0, Pi}]]  (* The upper half disk: height 4/(3 Pi) *)
```

```mathematica
In[1]:= RegionCentroid[Polygon[{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}, {{4, 0}, {6, 0}, {6, 1}, {4, 1}}}]]  (* Two polygons: the larger one counts for more *)
In[2]:= RegionCentroid[Polygon[{{0, 0}, {4, 0}, {4, 4}, {0, 4}} -> {{{2, 1}, {3, 1}, {3, 3}, {2, 3}}}]]  (* A plate with a rectangular hole *)
```

```mathematica
In[1]:= plate = Polygon[{{0, 0}, {6, 0}, {6, 1}, {1, 1}, {1, 5}, {0, 5}}]; RegionCentroid[plate]  (* Application: the balance point of an L-shaped plate *)
In[2]:= RegionMember[plate, RegionCentroid[plate]]  (* It lies outside the plate *)
In[3]:= Integrate[x, {x, 0, 1}, {y, 0, 1 - x}]/Area[Polygon[{{0, 0}, {1, 0}, {0, 1}}]]  (* The definition: the mean value of x over the triangle *)
In[4]:= RegionCentroid[Polygon[{{0, 0}, {1, 1}, {2, 2}}]]  (* A polygon of zero area stays unevaluated *)
```

### Notes

`RegionCentroid[region]` gives the mean position of the points of a plane region. Supported regions are `Polygon` (also several polygons, or an outer polygon with holes as `outer -> {hole1, ...}`), `Rectangle`, `Triangle`, `Disk` and `Annulus`, with their sectors.

Exact coordinates give exact results, and one approximate coordinate makes the result approximate. A polygon with fewer than three different vertices, or with zero area, has no area centroid and stays unevaluated.

See also: `Area`, `RegionMember`, `Mean`.
