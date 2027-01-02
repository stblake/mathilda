### Worked examples

```mathematica
In[1]:= CarmichaelLambda[15]  (* Smallest m with a^m equal to 1 mod 15 for every a coprime to 15 *)
In[2]:= Table[PowerMod[a, 4, 15], {a, {1, 2, 4, 7, 8, 11, 13, 14}}]  (* Checking that 4 works *)
In[3]:= EulerPhi[15]  (* Always a multiple of CarmichaelLambda *)
In[4]:= Table[CarmichaelLambda[2^k], {k, 1, 7}]  (* Powers of 2 are special: half of EulerPhi from 8 on *)
In[5]:= CarmichaelLambda[{7, 49, 561}]  (* Threads over lists *)
In[6]:= Mod[561 - 1, CarmichaelLambda[561]]  (* Zero for a composite number: 561 is a Carmichael number *)
In[7]:= Select[Range[2, 3000], CompositeQ[#] && Mod[# - 1, CarmichaelLambda[#]] == 0 &]  (* All Carmichael numbers below 3000 *)
In[8]:= Max[Table[MultiplicativeOrder[a, 35], {a, Select[Range[34], CoprimeQ[#, 35] &]}]] == CarmichaelLambda[35]  (* The largest order is reached *)
In[9]:= CarmichaelLambda[10^30 + 57]
In[10]:= With[{p = 61, q = 53, e = 17}, ModularInverse[e, CarmichaelLambda[p q]]]  (* A decryption exponent for RSA *)
In[11]:= {CarmichaelLambda[1], CarmichaelLambda[0], CarmichaelLambda[-15]}  (* Edge cases *)
```

### Notes

- `CarmichaelLambda[n]` is the exponent of the group of units modulo `n`. It divides `EulerPhi[n]`, and the two are equal exactly when `n` has a primitive root.
- The sign of `n` is ignored, and `CarmichaelLambda[0]` is 0.
- A symbolic argument stays unevaluated.
- See also `EulerPhi`, `MultiplicativeOrder`, `PrimitiveRoot`, `PowerMod`.
