### Worked examples

```mathematica
In[1]:= BesselYZero[0, 1]  (* an exact call stays symbolic *)
```

```mathematica
In[1]:= N[BesselYZero[1, 3], 30]  (* the third zero of BesselY[1, x] to 30 digits *)
```

```mathematica
In[1]:= BesselYZero[0, {1., 2., 3., 4.}]  (* an inexact index list evaluates element-wise *)
```

```mathematica
In[1]:= BesselYZero[1/2, 2.]  (* order 1/2 has its zeros at multiples of Pi/2 shifted by Pi *)
```

```mathematica
In[1]:= BesselYZero[0, 1., 10.]  (* with a third argument, the first zero greater than 10 *)
```

```mathematica
In[1]:= BesselY[0, N[BesselYZero[0, 2], 30]]  (* a check: BesselY vanishes at the computed zero *)
```

### Notes

- `BesselYZero[n, k]` is the k-th positive zero of `BesselY[n, x]`, for real n ≥ 0 and positive integer k. `BesselYZero[n, k, x0]` is the k-th zero greater than x0.
- An exact call stays unevaluated, so `N` (or an inexact argument) is needed to get a number.
- Machine values come from McMahon's expansion or a sign-change scan, polished by Newton's method. Higher precision refines that zero with Newton's method in arb.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `BesselJZero`, `BesselY`.
