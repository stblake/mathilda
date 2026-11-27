### Worked examples

```mathematica
In[1]:= MathieuS[2, 1, 3.2]  (* a machine-precision value *)
```

```mathematica
In[1]:= MathieuS[2, 1, 3.2`30]  (* 30 digits from a 30-digit argument *)
```

```mathematica
In[1]:= MathieuS[a, 0, z]  (* the q = 0 closed form *)
```

```mathematica
In[1]:= MathieuS[2, 1, -x]  (* odd in z *)
```

```mathematica
In[1]:= MathieuS[MathieuCharacteristicB[2, 1.], 1., 0.5]  (* at b_2(1) this is se_2 with the DLMF normalisation *)
```

```mathematica
In[1]:= MathieuS[MathieuCharacteristicA[2, 1.], 1., 0.5]  (* at an even characteristic value there is no periodic odd solution, and the Floquet limit 0 is returned *)
```

```mathematica
In[1]:= Series[MathieuS[3, 2, x], {x, 0, 5}]  (* a Taylor series from the differential equation *)
```

```mathematica
In[1]:= Table[MathieuC[2., 1., z] MathieuSPrime[2., 1., z] - MathieuCPrime[2., 1., z] MathieuS[2., 1., z], {z, {0.4, 1.1, 2.5}}]  (* the Wronskian of the even and odd solutions is constant *)
```

### Notes

- `MathieuS[a, q, z]` is the odd solution `Sum[c_k Sin[(nu + 2k) z]]`. It uses the same coefficients and exponent as `MathieuC`, so `MathieuC + I MathieuS` is the Floquet solution.
- At `a = b_n(q)` the value is `se_n` (DLMF normalisation). At `a = a_n(q)` the value returned is `0`, the limit of the Floquet-normalised odd function.
- For small `|z|` the value is computed from the Taylor series of the equation, so it stays relatively accurate as `z -> 0`.
- Exact rules: `q = 0` gives `Sin[Sqrt[a] z]`, and `z = 0` gives `0`.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
