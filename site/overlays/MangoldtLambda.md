### Worked examples

```mathematica
In[1]:= Table[MangoldtLambda[n], {n, 1, 12}]  (* the value Log[p] on prime powers, 0 elsewhere *)
```

```mathematica
In[1]:= N[MangoldtLambda[3^7]]  (* the exact Log[3], numericalised *)
```

```mathematica
In[1]:= MangoldtLambda[(10^20 + 39)^3]  (* a large prime power without factoring *)
```

```mathematica
In[1]:= Exp[Total[MangoldtLambda[Range[20]]]] == LCM @@ Range[20]  (* the exponentiated sum is the LCM *)
```

```mathematica
In[1]:= N[Total[MangoldtLambda[Range[100]]]]  (* the Chebyshev function psi(100) *)
```

```mathematica
In[1]:= Sum[MangoldtLambda[k]/k^s, {k, 1, Infinity}]  (* the Dirichlet series *)
```

```mathematica
In[1]:= {MangoldtLambda[-8], MangoldtLambda[9/2]}  (* nonpositive integers give 0; a rational stays *)
```

### Notes

- `MangoldtLambda[n]` is the von Mangoldt function: `Log[p]` when `n = p^k` for a prime `p` and `k >= 1`, and `0` otherwise, including `n = 1` and every `n <= 0`.
- The answer is exact (`Log[2]`, not `0.693...`). Apply `N` for a number.
- An inexact argument issues `MangoldtLambda::exact` and stays unevaluated. A rational, a symbol or a Gaussian integer stays unevaluated silently.
- There is deliberately no packed, `NDArray` or `Compile[]` surface: the values are symbolic logarithms, which no machine dtype holds.
- Attributes: `Listable`, `Protected`.
