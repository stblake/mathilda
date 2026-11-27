### Worked examples

```mathematica
In[1]:= WeierstrassZeta[0.3, {1., 2.}]  (* a machine-precision value *)
```

```mathematica
In[1]:= WeierstrassZeta[u, {0, 0}]  (* zero invariants *)
```

```mathematica
In[1]:= WeierstrassZeta[u, {12, -8}]  (* the double-root closed form *)
```

```mathematica
In[1]:= D[WeierstrassZeta[u, {g2, g3}], u]  (* the derivative is -wp *)
```

```mathematica
In[1]:= w1 = First[WeierstrassHalfPeriods[{2., 3.}]]; Chop[WeierstrassZeta[0.3 + 2 w1, {2., 3.}] - WeierstrassZeta[0.3, {2., 3.}] - 2 WeierstrassZeta[w1, {2., 3.}]]  (* quasi-periodic: a shift by 2 w1 adds 2 zeta(w1) *)
```

```mathematica
In[1]:= WeierstrassZeta[-u, {g2, g3}]  (* odd in u *)
```

```mathematica
In[1]:= N[WeierstrassZeta[1/2, {2, 3}], 30]  (* 30 digits *)
```

### Notes

- `WeierstrassZeta[u, {g2, g3}]` satisfies `zeta' = -wp` and `zeta ~ 1/u` at `0`. It is not periodic: `zeta(u + 2 w) = zeta(u) + 2 zeta(w)` for a half-period `w`.
- The machine value is `2 eta z + Pi theta1'/theta1 - 2 Pi I n` on the reduced lattice. That is the same plan as `WeierstrassP`, shared by packed arrays and `Compile[]`.
- Attributes: `NumericFunction`, `Protected`.
