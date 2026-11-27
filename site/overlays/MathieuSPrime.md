### Worked examples

```mathematica
In[1]:= MathieuSPrime[2, 1, 3.2]  (* a machine-precision value *)
```

```mathematica
In[1]:= N[MathieuSPrime[2, 1, 1/2], 25]  (* 25 digits *)
```

```mathematica
In[1]:= MathieuSPrime[a, 0, z]  (* the q = 0 closed form *)
```

```mathematica
In[1]:= MathieuSPrime[2, 1, -x]  (* even in z, as the derivative of an odd function *)
```

```mathematica
In[1]:= MathieuSPrime[2., 1., {0., 0.5, 1.}]  (* threads over a list *)
```

```mathematica
In[1]:= D[MathieuSPrime[a, q, x], x]  (* the Mathieu equation *)
```

```mathematica
In[1]:= Integrate[MathieuSPrime[a, q, x], x]  (* integrates back to MathieuS *)
```

### Notes

- `MathieuSPrime[a, q, z]` is the `z`-derivative of `MathieuS[a, q, z]`, with the same coefficients and normalisation.
- `D[MathieuSPrime[a, q, x], x]` is `(-a + 2 q Cos[2 x]) MathieuS[a, q, x]`.
- Exact rule: `q = 0` gives `Sqrt[a] Cos[Sqrt[a] z]`. Like `MathieuS`, it switches to the Taylor series of the equation for small `|z|`.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
