### Worked examples

```mathematica
In[1]:= GegenbauerC[3, lambda, x]  (* an explicit polynomial for a symbolic lambda *)
```

```mathematica
In[1]:= GegenbauerC[n, 1, x]  (* the case lambda = 1 is ChebyshevU *)
```

```mathematica
In[1]:= GegenbauerC[n, 1/2, x]  (* the case lambda = 1/2 is LegendreP *)
```

```mathematica
In[1]:= GegenbauerC[2, -1/2, x]  (* the explicit sum stays finite at lambda = -1/2 *)
```

```mathematica
In[1]:= GegenbauerC[4, x]  (* the two-argument form is 2 ChebyshevT[n, x]/n *)
```

```mathematica
In[1]:= N[GegenbauerC[5/2, 3/4, 1/3], 30]  (* a non-integer degree, through 2F1 *)
```

```mathematica
In[1]:= GegenbauerC[10, 1.5, {-0.5, 0., 0.5}]  (* a machine-real list, by the three-term recurrence *)
```

```mathematica
In[1]:= GegenbauerC[3, 2, 0.5 + 0.5 I]  (* a complex argument *)
```

### Notes

- `GegenbauerC[n, λ, z]` is the ultraspherical polynomial Cₙ^λ(z), continued to non-integer n through 2F1.
- `GegenbauerC[n, 0, z] = 0`. The two-argument form is the λ → 0 limit of Cₙ^λ/λ, namely `2 ChebyshevT[n, z]/n`.
- Exact integer degrees up to 400 expand to explicit polynomials. Larger exact degrees stay unevaluated.
- `D[GegenbauerC[n, l, z], z] = 2 l GegenbauerC[n - 1, l + 1, z]`. Attributes: `Listable`, `NumericFunction`, `Protected`.
