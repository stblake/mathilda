### Worked examples

```mathematica
In[1]:= JacobiP[3, 1, 2, x]  (* an exact rational-coefficient polynomial *)
```

```mathematica
In[1]:= JacobiP[n, a, b, 1]  (* the value at x = 1 for every degree *)
```

```mathematica
In[1]:= JacobiP[2, 0, 0, x] == LegendreP[2, x]  (* the case a = b = 0 is LegendreP *)
```

```mathematica
In[1]:= N[JacobiP[5/2, 1/3, 1/4, 1/5], 30]  (* a non-integer degree, through Hypergeometric2F1 *)
```

```mathematica
In[1]:= JacobiP[50, 0.5, 1.5, {-0.9, 0., 0.99}]  (* degree 50 over a machine-real list, by the stable recurrence *)
```

```mathematica
In[1]:= JacobiP[4, 1, 2, 0.3 + 0.4 I]  (* a complex argument *)
```

```mathematica
In[1]:= D[JacobiP[n, a, b, x], x]  (* the x-derivative shifts every parameter by one *)
```

### Notes

- `JacobiP[n, a, b, x]` is Pₙ^(a,b)(x), orthogonal on [−1, 1] with weight (1 − x)^a (1 + x)^b.
- Inexact arguments with an integer degree use the three-term recurrence, not the expanded polynomial, whose coefficients cancel badly near x = 1.
- Symbolic a or b expand only up to degree 40, and exact numeric parameters up to degree 2000. Beyond those limits the call stays unevaluated.
- Attributes: `Listable`, `NumericFunction`, `Protected`. `GegenbauerC` is the special case a = b = λ − 1/2.
