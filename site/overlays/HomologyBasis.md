### Worked examples

```mathematica
In[1]:= h = HomologyBasis[y^2 - x^3 + x, {x, y}]; Keys[h]  (* the result is an Association *)
```

```mathematica
In[1]:= {h["a"], h["b"]}  (* genus 1: one a-cycle and one b-cycle, each a single fundamental cycle of the lifted path graph *)
```

```mathematica
In[1]:= Length /@ h["Cycles"]  (* five fundamental cycles, closed walks of 16 to 18 steps; only two are needed for the basis *)
```

```mathematica
In[1]:= Take[h["Cycles"][[4]], 4]  (* each step is a Voronoi vertex x and a 1-based sheet index in the fibre over x *)
```

```mathematica
In[1]:= {AllTrue[h["Cycles"], First[#] == Last[#] &], Union[Flatten[h["Cycles"][[All, All, 2]]]]}  (* every cycle is closed and visits both sheets *)
```

```mathematica
In[1]:= k = HomologyBasis[x^3 y + y^3 + x, {x, y}]; {Length[k["Cycles"]], Dimensions[k["a"]], Dimensions[k["b"]]}  (* the Klein quartic: 22 cycles, of which a 2g = 6 dimensional symplectic basis is extracted *)
```

```mathematica
In[1]:= k["a"][[3]]  (* basis cycles can be integer combinations of several fundamental cycles *)
```

```mathematica
In[1]:= Length[AlgebraicCurve[y^2 - x^5 + 1, {x, y}]["HomologyBasis"]["a"]]  (* the property form; the number of a-cycles is the genus *)
```

```mathematica
In[1]:= HomologyBasis[y^2 - x^2 - 1, {x, y}]  (* genus 0 has no first homology: ::genus *)
```

### Notes

- The result is `<|"Cycles" -> {...}, "a" -> {...}, "b" -> {...}|>`. `"Cycles"` lists
  the fundamental cycles of a spanning tree of the lifted Voronoi path graph.
  Each one is a closed list of `{x, sheet}` pairs, where x is a vertex of the
  path graph (a machine complex) and sheet is the index of the root of f(x, y)
  in that vertex's fibre order. `"a"` and `"b"` are g × m integer matrices, and
  row i gives a_i (or b_i) as a combination of the m cycles.
- The basis is canonical: a_i · b_j = δ_ij and a_i · a_j = b_i · b_j = 0. The
  intersections are read off the rotation system of the planar path graph and
  reduced by integer symplectic Gram–Schmidt (`::homol` if the rank is not 2g).
- The orientation is fixed by the periods. If Ω = A⁻¹B would have a negative
  definite imaginary part, every b-cycle is negated. `PeriodMatrix` integrates
  exactly these cycles.
- Outputs are long. Inspect `Length[h["Cycles"]]`, `h["a"]` and `h["b"]` rather
  than the full Association. The cycles are geometric data (paths), not exact
  objects.
- `WorkingPrecision` is accepted, as for `PeriodMatrix`. The cycles themselves
  are computed in machine precision.
- Attributes: `Protected`. Same as `c["HomologyBasis"]`. Corresponds to Maple's
  `algcurves[homology]`, which uses a Tretkoff spanning tree instead of the
  Voronoi graph.
- See also: `MonodromyGroup`, `PeriodMatrix`, `AbelMap`, `SiegelReduce`.
