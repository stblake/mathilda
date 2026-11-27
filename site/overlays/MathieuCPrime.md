### Worked examples

```mathematica
In[1]:= MathieuCPrime[2, 1, 3.2]  (* a machine-precision value *)
```

```mathematica
In[1]:= (MathieuC[2, 1, 3.2`30 + 10^-10] - MathieuC[2, 1, 3.2`30 - 10^-10])/(2 10^-10)  (* a central difference of MathieuC agrees *)
```

```mathematica
In[1]:= N[MathieuCPrime[2, 1, 1/3], 25]  (* 25 digits *)
```

```mathematica
In[1]:= MathieuCPrime[a, 0, z]  (* the q = 0 closed form *)
```

```mathematica
In[1]:= MathieuCPrime[a, q, 0]  (* the derivative of an even function vanishes at 0 *)
```

```mathematica
In[1]:= MathieuCPrime[2, 1, -x]  (* odd in z *)
```

```mathematica
In[1]:= D[MathieuCPrime[a, q, x], x]  (* the Mathieu equation *)
```

```mathematica
In[1]:= Integrate[MathieuCPrime[a, q, x], x]  (* integrates back to MathieuC *)
```

### Notes

- `MathieuCPrime[a, q, z]` is the `z`-derivative of `MathieuC[a, q, z]`, with the same coefficients, exponent and normalisation.
- `D[MathieuCPrime[a, q, x], x]` is `(-a + 2 q Cos[2 x]) MathieuC[a, q, x]`, so every higher derivative closes in `MathieuC` and `MathieuCPrime`. Derivatives in `a` and `q` stay inert.
- Exact rules: `q = 0` gives `-Sqrt[a] Sin[Sqrt[a] z]`, `z = 0` gives `0`, and a superficially negative `z` flips the sign.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
