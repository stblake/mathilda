### Worked examples

```mathematica
In[1]:= MonodromyGroup[y^2 - x^3 + x, {x, y}]  (* a double cover: each finite branch point swaps the two sheets, and so does infinity *)
```

```mathematica
In[1]:= m = MonodromyGroup[y^4 - x^4 - 1, {x, y}]; m["Monodromy"]  (* the Fermat quartic: a cyclic cover, totally ramified over the four roots of x^4 + 1 *)
```

```mathematica
In[1]:= Total[Map[Total[Length /@ First[#] - 1] &, m["Monodromy"][[All, 2]]]]  (* the ramification sum Σ(e - 1) = 12 with nothing over infinity, so 2g - 2 = -2·4 + 12 and g = 3 *)
```

```mathematica
In[1]:= Chop[(y^4 - x^4 - 1) /. {x -> m["BasePoint"], y -> #} & /@ m["Sheets"]]  (* the "Sheets" entries are the roots of f(x0, y), in the order that numbers them *)
```

```mathematica
In[1]:= GroupOrder[PermutationGroup[m["Monodromy"][[All, 2]]]]  (* the monodromy group of the Galois cover y^4 = x^4 + 1 is Z/4 *)
```

```mathematica
In[1]:= k = MonodromyGroup[x^3 y + y^3 + x, {x, y}]; {Length[k["Monodromy"]], GroupOrder[PermutationGroup[k["Monodromy"][[All, 2]]]]}  (* the Klein quartic over the x-line: 8 branch points and group S3 *)
```

```mathematica
In[1]:= AlgebraicCurve[y^3 - x^4 + x^2, {x, y}]["MonodromyGroup"]["Monodromy"]  (* a superelliptic curve: 3-cycles, inverted at the double root x = 0 *)
```

```mathematica
In[1]:= MonodromyGroup[x^3 y + y^3 + x, {x, y}, WorkingPrecision -> 30] === MonodromyGroup[x^3 y + y^3 + x, {x, y}]  (* the option WorkingPrecision is accepted but changes nothing: the permutations are discrete and the labels are machine numbers *)
```

```mathematica
In[1]:= MonodromyGroup[y^2 - x^2 (x - 1) (x - 2) (x - 3), {x, y}]["Monodromy"]  (* the node over x = 0 is an apparent branch point: the sheets meet there without ramifying *)
```

```mathematica
In[1]:= MonodromyGroup[y^2 - x^2 - 1, {x, y}]  (* genus 0 is refused with ::genus *)
```

### Notes

- The result is
  `<|"BasePoint" -> x0, "Sheets" -> {y1, ..., yn}, "Monodromy" -> {b -> Cycles[...], ...}|>`.
  It covers the projection (x, y) ↦ x of degree n = deg_y f. Sheet k is the k-th
  root in `"Sheets"`. The permutation attached to b comes from continuing the
  sheets once counterclockwise around b alone, along a loop based at x0.
- The branch points b are the roots of disc_y(f)·lc_y(f), as machine numbers.
  Components below 10⁻¹³ of the scale print as 0. Some of these points can be
  apparent: they are singular points of the plane model where the sheets meet
  but do not ramify, and their permutation is then the identity. The monodromy
  at ∞ is not listed.
- The loops run along the boundaries of the Voronoi cells of the branch points.
  The same path graph is used by `HomologyBasis`, `PeriodMatrix` and `AbelMap`,
  and it is cached on the curve.
- The continuation is a step-controlled Newton method (a root may move at most
  a quarter of its separation per step). It is not interval-certified. Branch
  points closer than about 10⁻¹⁰ relative to their size give `::path`.
- Genus-0 curves are refused (`::genus`), although their monodromy is defined.
- Attributes: `Protected`. Same as `c["MonodromyGroup"]`. Corresponds to Maple's
  `algcurves[monodromy]`.
- See also: `HomologyBasis`, `PeriodMatrix`, `AlgebraicCurveGenus`, `Cycles`,
  `PermutationGroup`.
