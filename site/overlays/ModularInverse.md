### Worked examples

```mathematica
In[1]:= ModularInverse[3, 11]  (* 3*4 = 12, which is 1 mod 11 *)
In[2]:= Mod[3 ModularInverse[3, 11], 11]
In[3]:= ModularInverse[3, 11] == PowerMod[3, -1, 11]
In[4]:= Table[ModularInverse[a, 7], {a, 1, 6}]
In[5]:= ModularInverse[-3, 11]  (* A negative number *)
In[6]:= ModularInverse[3, -11]  (* A negative modulus gives a residue of that sign *)
In[7]:= Quiet[ModularInverse[4, 6]]  (* 4 and 6 have a common factor, so there is no inverse and the call stays as it is *)
In[8]:= ModularInverse[2 + I, 5 + 2 I]  (* Gaussian integers *)
In[9]:= Mod[(2 + I) ModularInverse[2 + I, 5 + 2 I], 5 + 2 I]
In[10]:= ModularInverse[10^20 + 39, 2^89 - 1]
In[11]:= With[{d = ModularInverse[17, 60 52]}, PowerMod[PowerMod[65, 17, 61 53], d, 61 53]]  (* RSA: encrypt 65, then decrypt it *)
In[12]:= Mod[5 ModularInverse[7, 31], 31]  (* The solution of 7 x = 5 mod 31 *)
```

### Notes

- `ModularInverse[a, m]` is the integer `r` with `a r` congruent to 1 modulo `m`, in the range from 0 to `m - 1` for a positive `m`. It exists when `a` and `m` have no common factor.
- Without an inverse the message `ModularInverse::ninv` is given and the call stays unevaluated. A modulus of 0 gives `ModularInverse::intnz`.
- It is not `Listable`. Use `Table` or `Map` for several values.
- See also `PowerMod`, `ExtendedGCD`, `Mod`, `ChineseRemainder`.
