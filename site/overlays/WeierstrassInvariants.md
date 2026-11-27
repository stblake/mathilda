### Worked examples

```mathematica
In[1]:= WeierstrassInvariants[{1., 0.5 + 1.2 I}]  (* numeric half-periods *)
```

```mathematica
In[1]:= WeierstrassHalfPeriods[WeierstrassInvariants[{1., 0.5 + 1.2 I}]]  (* a reduced basis is recovered by WeierstrassHalfPeriods *)
```

```mathematica
In[1]:= WeierstrassInvariants[{1, I}]  (* the square lattice in closed form *)
```

```mathematica
In[1]:= N[WeierstrassInvariants[{1, I}], 20]  (* and its numerical value *)
```

```mathematica
In[1]:= WeierstrassInvariants[{1, (-1)^(1/3)}]  (* the hexagonal lattice in closed form *)
```

```mathematica
In[1]:= WeierstrassInvariants[{1., 1. I}]  (* machine half-periods of the square lattice *)
```

### Notes

- `WeierstrassInvariants[{w1, w3}]` gives `{g2, g3}` of the lattice spanned by `2 w1` and `2 w3`, computed from theta constants after the basis is reduced. An imaginary part below rounding is cleared.
- Dependent half-periods (a zero, or a real ratio `w3/w1`) emit `EllipticReducedHalfPeriods::nind` and stay unevaluated.
- Exact closed forms exist for the square (`w3/w1 = I`) and hexagonal (`w3/w1 = (-1)^(1/3)`) lattices. The hexagonal ratio must be written in the `(-1)^(1/3)` form: `{1, E^(I Pi/3)}` stays unevaluated.
- Attributes: `Protected`.
