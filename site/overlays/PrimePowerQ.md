### Worked examples

```mathematica
In[1]:= {PrimePowerQ[8], PrimePowerQ[6], PrimePowerQ[-27], PrimePowerQ[1], PrimePowerQ[0]}  (* prime powers up to sign; 0 and 1 are not *)
```

```mathematica
In[1]:= Select[Range[30], PrimePowerQ]  (* the prime powers up to 30 *)
```

```mathematica
In[1]:= PrimePowerQ[(2^61 - 1)^5]  (* a bignum: one perfect-power reduction and one primality test *)
```

```mathematica
In[1]:= PrimePowerQ[{1/25, 2/3, 3 + 4 I, 5 (2 + I)}]  (* rationals by their reciprocal; Gaussian integers automatically *)
```

```mathematica
In[1]:= PrimePowerQ[{5, 3}, GaussianIntegers -> True]  (* 5 = (2 + I)(2 - I) is not a Gaussian prime power *)
```

```mathematica
In[1]:= PackedArrayQ[PrimePowerQ[Range[100]]]  (* an integer buffer answers with a packed boolean list *)
```

```mathematica
In[1]:= PrimePowerQ[x]  (* any other exact expression is False *)
```

### Notes

- `PrimePowerQ[n]` is `True` when `n` is `p^k` (`k >= 1`) for a prime `p`, up to sign. `0` and `+-1` are not prime powers. A rational is tested by its reciprocal, and any other exact expression gives `False`.
- Gaussian integers are handled automatically. `GaussianIntegers -> True` tests every integer over `Z[I]`, so `5 = (2 + I)(2 - I)` gives `False` and `3` gives `True`.
- No factorisation is needed. A machine integer uses trial division, Miller–Rabin and small perfect-power roots. A bignum uses a perfect-power reduction and one primality test on the root.
- An inexact number issues `PrimePowerQ::exact` and stays unevaluated. Packed integer buffers and `Compile[]` use the same helper.
- Attributes: `Listable`, `Protected`.
