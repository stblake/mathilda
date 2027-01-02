---
status: Stable
references:
  - "von zur Gathen & Gerhard, \"Modern Computer Algebra\" (3rd ed.), Ch. 6 (resultants and the Sylvester matrix)."
  - "Geddes, Czapor & Labahn, \"Algorithms for Computer Algebra\" (1992), Ch. 7 (subresultant PRS)."
---
### Worked examples

```mathematica
In[1]:= Resultant[x^2 - 1, x^2 - 4, x]
Out[1]= 9
```

```mathematica
In[1]:= Resultant[x^2 - 2, x^2 - 3, x]
Out[1]= 1
```

```mathematica
In[1]:= Resultant[x^2 + a, x + b, x]
Out[1]= a + b^2
```

```mathematica
In[1]:= Resultant[x^2 - y, x^2 + y, x]
Out[1]= 4 y^2
```

```mathematica
In[1]:= Resultant[x^2 + a x + b, 2 x + a, x]
Out[1]= -a^2 + 4 b
```

```mathematica
In[1]:= Resultant[x^3 + p x + q, 3 x^2 + p, x]
Out[1]= 4 p^3 + 27 q^2
```

```mathematica
In[1]:= Factor[Resultant[x^2 + y^2 - 1, x + y - 1, x]]
Out[1]= 2 y (-1 + y)
```

```mathematica
In[8]:= Resultant[x^2 + 1, x + 3, x]  (* nonzero, so there is no common root over the rationals *)
In[9]:= Resultant[x^2 + 1, x + 3, x, Modulus -> 5]  (* 0: modulo 5 the two share the root x = 2 *)
In[10]:= Resultant[x^2 + a, x + b, x, Modulus -> 3]  (* coefficients in other variables are reduced too *)
In[11]:= Resultant[x^2 + 1, x + 3, x, Method -> Automatic]  (* Automatic is the only accepted method *)
In[12]:= Resultant[u - t^2, v - t^3, t]  (* eliminating the parameter t gives the implicit equation of a cusp *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Only `Automatic` is accepted; any other value leaves the call unevaluated. The algorithm is chosen from the coefficients (see the implementation notes). |
| `Modulus` | `0` | `0` gives the exact resultant. A positive integer `m` computes the exact resultant and reduces its coefficients modulo `m`. A negative or non-integer value leaves the call unevaluated. |

### Notes

`Resultant[p, q, x]` returns an expression in the remaining variables that
vanishes exactly when `p` and `q` share a common root in `x` (or both leading
coefficients vanish). For `x^2 - 1` and `x^2 - 4` (roots `±1` and `±2`) the value
is the nonzero `9`, confirming no shared root, whereas eliminating `x` from
`x^2 - y` and `x^2 + y` gives `4 y^2`, which is zero only at `y = 0`.
The resultant of `p` and its derivative is, up to sign and the leading
coefficient, the `Discriminant` of `p`.
