### Worked examples

```mathematica
In[1]:= EllipticTheta[3, 0, 0]  (* at nome 0, theta_3 and theta_4 equal 1 *)
```

```mathematica
In[1]:= EllipticTheta[1, 0, q]  (* the first theta function vanishes at u = 0 inside the unit disc *)
```

```mathematica
In[1]:= EllipticTheta[3, 0.5, 0.1]  (* a machine value *)
```

```mathematica
In[1]:= N[EllipticTheta[2, 1/3, 1/5], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= EllipticTheta[4, {0., 0.5, 1.0}, 0.3]  (* a machine-real list of u values *)
```

```mathematica
In[1]:= EllipticTheta[1, 0.5 + 0.2 I, 0.3]  (* a complex u *)
```

```mathematica
In[1]:= EllipticTheta[3, 0.99]  (* the two-argument form at u = 0, close to |q| = 1 *)
```

```mathematica
In[1]:= D[EllipticTheta[2, u, q], u]  (* the u-derivative is EllipticThetaPrime *)
```

### Notes

- `EllipticTheta[a, u, q]` is the Jacobi theta function θₐ(u, q), for a = 1, 2, 3, 4 and nome |q| < 1. `EllipticTheta[a, q]` is θₐ(0, q).
- The q-series is summed in double precision for |q| ≤ 0.98. Near |q| = 1, arb's modular reduction gives uniform accuracy.
- A first argument other than 1–4 emits `EllipticTheta::etype` and leaves the call unevaluated.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`. The machine kernel is shared with packed arrays and `Compile[]`.
