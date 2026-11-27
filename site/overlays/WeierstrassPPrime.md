### Worked examples

```mathematica
In[1]:= WeierstrassPPrime[0.3, {1., 2.}]  (* a machine-precision value *)
```

```mathematica
In[1]:= p = WeierstrassP[0.7, {2., 3.}]; pp = WeierstrassPPrime[0.7, {2., 3.}]; Chop[pp^2 - (4 p^3 - 2 p - 3)]  (* the defining differential equation holds *)
```

```mathematica
In[1]:= WeierstrassPPrime[u, {12, -8}]  (* the double-root closed form *)
```

```mathematica
In[1]:= WeierstrassPPrime[-u, {g2, g3}]  (* odd in u *)
```

```mathematica
In[1]:= D[WeierstrassPPrime[u, {g2, g3}], u]  (* the second derivative is 6 wp^2 - g2/2 *)
```

```mathematica
In[1]:= Integrate[WeierstrassPPrime[u, {g2, g3}], u]  (* integrates back to WeierstrassP *)
```

```mathematica
In[1]:= N[WeierstrassPPrime[1/2, {2, 3}], 30]  (* 30 digits *)
```

```mathematica
In[1]:= Series[WeierstrassPPrime[u, {g2, g3}], {u, 0, 3}]  (* a triple pole at 0 *)
```

### Notes

- `WeierstrassPPrime[u, {g2, g3}]` is the `u`-derivative of `WeierstrassP`. It is odd in `u`, with a triple pole at `0` (`{0, 0}` gives `-2/u^3`).
- It is computed together with `wp` from the same theta quotients and plan, so `wp'^2 = 4 wp^3 - g2 wp - g3` holds to rounding.
- Attributes: `NumericFunction`, `Protected`.
