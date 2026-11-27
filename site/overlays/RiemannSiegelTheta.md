### Worked examples

```mathematica
In[1]:= RiemannSiegelTheta[0]  (* the function is odd, so it is 0 at the origin *)
```

```mathematica
In[1]:= RiemannSiegelTheta[t]  (* a symbolic argument stays unevaluated *)
```

```mathematica
In[1]:= N[RiemannSiegelTheta[10], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= RiemannSiegelTheta[{-10., 10., 17.8455995}]  (* a machine-real list; theta passes through 0 near t = 17.8456 *)
```

```mathematica
In[1]:= RiemannSiegelTheta[1.0 + 2.0 I]  (* a complex argument *)
```

### Notes

- `RiemannSiegelTheta[t]` is Im log Γ(1/4 + i t/2) − t log(π)/2 for real t, continued analytically to complex t. It is the phase that makes `RiemannSiegelZ` real.
- Values come from arb's `acb_dirichlet_hardy_theta`, rounded to machine precision for machine input. The same helper serves packed arrays and `Compile[]`.
- Attributes: `Listable`, `NumericFunction`, `Protected`.
