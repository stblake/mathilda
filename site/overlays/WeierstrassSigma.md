### Worked examples

```mathematica
In[1]:= WeierstrassSigma[0.3, {1., 2.}]  (* a machine-precision value *)
```

```mathematica
In[1]:= WeierstrassSigma[u, {0, 0}]  (* zero invariants *)
```

```mathematica
In[1]:= WeierstrassSigma[u, {12, -8}]  (* the double-root closed form *)
```

```mathematica
In[1]:= D[WeierstrassSigma[u, {g2, g3}], u]  (* the logarithmic derivative is WeierstrassZeta *)
```

```mathematica
In[1]:= WeierstrassSigma[0., {1., 2.}]  (* an entire function with a simple zero at 0 *)
```

```mathematica
In[1]:= WeierstrassSigma[-u, {g2, g3}]  (* odd in u *)
```

```mathematica
In[1]:= N[WeierstrassSigma[1, {1, 2}], 30]  (* 30 digits *)
```

```mathematica
In[1]:= WeierstrassSigma[{0.5, 1.0}, {2., 3.}]  (* a list of u threads *)
```

### Notes

- `WeierstrassSigma[u, {g2, g3}]` is entire and odd, with `sigma'/sigma = WeierstrassZeta` and `sigma ~ u` at `0`.
- The machine value is `theta1` times an exponential whose exponent is formed in double-double, so it stays accurate many periods out. Arbitrary precision uses arb.
- Attributes: `NumericFunction`, `Protected`.
