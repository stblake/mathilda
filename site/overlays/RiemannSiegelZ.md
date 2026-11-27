### Worked examples

```mathematica
In[1]:= RiemannSiegelZ[0]  (* the value at 0 is Zeta[1/2] *)
```

```mathematica
In[1]:= N[RiemannSiegelZ[1], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= RiemannSiegelZ[{10., 14.134725141734693, 20.}]  (* a machine-real list; the middle point is the first zeta zero *)
```

```mathematica
In[1]:= RiemannSiegelZ[-10.] == RiemannSiegelZ[10.]  (* the function is even *)
```

```mathematica
In[1]:= Abs[RiemannSiegelZ[25.]] - Abs[Zeta[1/2 + 25. I]]  (* the modulus matches zeta on the critical line *)
```

```mathematica
In[1]:= RiemannSiegelZ[1.0 + 0.5 I]  (* a complex argument *)
```

### Notes

- `RiemannSiegelZ[t]` is Hardy's function exp(i θ(t)) ζ(1/2 + i t). It is real for real t, and its real zeros are the zeta zeros on the critical line.
- Values come from arb's `acb_dirichlet_hardy_z`. A value arb cannot certify (for example |t| > 10^18) stays unevaluated rather than returning an unreliable number.
- Attributes: `Listable`, `NumericFunction`, `Protected`. The machine helper is shared with packed arrays and `Compile[]`.
