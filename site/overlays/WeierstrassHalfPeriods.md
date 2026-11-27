### Worked examples

```mathematica
In[1]:= WeierstrassHalfPeriods[{2., 3.}]  (* negative discriminant: w1 is real, w3 = w1/2 + I y *)
```

```mathematica
In[1]:= WeierstrassHalfPeriods[{4., 1.}]  (* positive discriminant: one real and one imaginary half-period *)
```

```mathematica
In[1]:= N[WeierstrassHalfPeriods[{2, 3}], 25]  (* 25 digits *)
```

```mathematica
In[1]:= WeierstrassHalfPeriods[{1., 0.}]  (* g3 = 0: the square lattice *)
```

```mathematica
In[1]:= WeierstrassHalfPeriods[{0., 1.}]  (* g2 = 0: the hexagonal lattice *)
```

```mathematica
In[1]:= WeierstrassHalfPeriods[{12, -8}]  (* a double root: one half-period is infinite *)
```

```mathematica
In[1]:= WeierstrassHalfPeriods[{0, 0}]  (* both half-periods are infinite *)
```

```mathematica
In[1]:= WeierstrassInvariants[WeierstrassHalfPeriods[{2., 3.}]]  (* WeierstrassInvariants inverts it *)
```

### Notes

- `WeierstrassHalfPeriods[{g2, g3}]` returns `{w1, w3}` with `tau = w3/w1` in the closed fundamental domain (`|Re tau| <= 1/2`, `|tau| >= 1`; `Re tau = +1/2` on that boundary and `Re tau >= 0` on `|tau| = 1`), then `Re w1 > 0`. Function values do not depend on this choice.
- Exact invariants evaluate only for `{0, 0}` and for a double root of `4t^3 - g2 t - g3`; otherwise apply `N`.
- Attributes: `Protected`.
