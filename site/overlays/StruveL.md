### Worked examples

```mathematica
In[1]:= StruveL[1/2, z]  (* a half-odd-integer order is elementary *)
```

```mathematica
In[1]:= StruveL[-1, z]  (* a negative integer order is StruveL[n, z] plus a Laurent polynomial *)
```

```mathematica
In[1]:= StruveL[3, 0]  (* the function vanishes at z = 0 for nu > -1 *)
```

```mathematica
In[1]:= N[StruveL[1/3, 2], 30]  (* arbitrary precision *)
```

```mathematica
In[1]:= StruveL[{0, 1, 2}, 1.5]  (* threads over a list of orders *)
```

```mathematica
In[1]:= StruveL[0.5, 1.0 + 2.0 I]  (* a complex argument *)
```

```mathematica
In[1]:= D[StruveL[nu, z], z]  (* the z-derivative *)
```

### Notes

- `StruveL[nu, z]` is the modified Struve function L_ν(z) = (z/2)^(ν+1) Σ (z/2)^(2k)/(Γ(k + 3/2) Γ(k + ν + 3/2)).
- Exact orders other than half-odd integers and negative integers stay unevaluated. `N` evaluates them.
- Machine real arguments use a shared `double` kernel, also used by packed arrays and `Compile[]`. Complex and higher-precision arguments use arb's regularized 1F2.
- Attributes: `Listable`, `NumericFunction`, `Protected`. See also `StruveH`, `BesselI`.
