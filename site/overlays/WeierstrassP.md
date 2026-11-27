### Worked examples

```mathematica
In[1]:= WeierstrassP[0.3, {1., 2.}]  (* a machine-precision value *)
```

```mathematica
In[1]:= N[WeierstrassP[3/10, {1, 2}], 30]  (* 30 digits through arb *)
```

```mathematica
In[1]:= WeierstrassP[u, {12, -8}]  (* a double root of the cubic degenerates to a hyperbolic form *)
```

```mathematica
In[1]:= WeierstrassP[u, {0, 0}]  (* zero invariants *)
```

```mathematica
In[1]:= WeierstrassP[0.3 + 0.2 I, {1., 2.}]  (* complex argument *)
```

```mathematica
In[1]:= w = WeierstrassHalfPeriods[{2., 3.}]; Chop[WeierstrassP[0.4 + 2 w[[1]], {2., 3.}] - WeierstrassP[0.4, {2., 3.}]]  (* periodic with period 2 w1 *)
```

```mathematica
In[1]:= Series[WeierstrassP[u, {g2, g3}], {u, 0, 4}]  (* the Laurent series at the double pole *)
```

```mathematica
In[1]:= WeierstrassP[{0.1, 0.2, 0.3}, {1., 2.}]  (* a list of u threads *)
```

### Notes

- `WeierstrassP[u, {g2, g3}]` is the elliptic function `wp` solving `wp'^2 = 4 wp^3 - g2 wp - g3`, with a double pole at `u = 0`. It is even in `u`; `WeierstrassP[0, {g2, g3}]` is `ComplexInfinity`.
- Closed forms are returned for `{0, 0}` (`1/u^2`) and for a double root of the cubic (`Csch`/`Cot` forms, e.g. `WeierstrassP[u, {3, 1}] = 1 + 3/2 Cot[Sqrt[3/2] u]^2`).
- Machine values come from theta functions on a certified, reduced lattice. Packed/`NDArray` `u` and `Compile[]` use the same helper, and arbitrary precision uses arb.
- `D` gives `WeierstrassPPrime`; derivatives in `g2` and `g3` have closed forms.
- Attributes: `NumericFunction`, `Protected`.
