### Worked examples

```mathematica
In[1]:= MathieuC[2, 1, 3.2]  (* a machine-precision value *)
```

```mathematica
In[1]:= MathieuC[2, 1, 3.2`20]  (* arbitrary precision follows the precision of the input *)
```

```mathematica
In[1]:= N[MathieuC[2, 1, 37/10], 30]  (* exact arguments stay symbolic until N is applied *)
```

```mathematica
In[1]:= MathieuC[a, 0, z]  (* at q = 0 the equation is y'' + a y = 0 *)
```

```mathematica
In[1]:= MathieuC[2, 1, -x]  (* even in z *)
```

```mathematica
In[1]:= MathieuC[MathieuCharacteristicA[2, 1.], 1., 0.5]  (* at a characteristic value this is ce_2 with the DLMF normalisation *)
```

```mathematica
In[1]:= MathieuC[2., 1., {0., 0.5, 1.}]  (* threads over a list of points *)
```

```mathematica
In[1]:= MathieuC[1.5, 2., 0.3 + 0.2 I]  (* complex argument *)
```

```mathematica
In[1]:= D[MathieuC[a, q, x], {x, 2}]  (* the second derivative closes through the Mathieu equation *)
```

### Notes

- `MathieuC[a, q, z]` is the even solution of `y'' + (a - 2 q Cos[2 z]) y = 0`, written as the Floquet sum `Sum[c_k Cos[(nu + 2k) z]]`. For a generic exponent `nu` the coefficients are normalised by `Sum[c_k^2] = 1`; at a characteristic value `a = a_r(q)` the function is `ce_r` with DLMF's normalisation and sign.
- At an odd characteristic value `a = b_n(q)` there is no periodic even solution, and the value returned is `0.` (the Floquet limit).
- Exact rules: `q = 0` gives `Cos[Sqrt[a] z]` (and `1/Sqrt[2]` for `a = q = 0`); a superficially negative `z` is flipped. All-exact numeric input otherwise stays unevaluated.
- One machine helper serves the scalar path, packed/`NDArray` buffers in `z`, and `Compile[]`, so all of them give the same answer.
- Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
