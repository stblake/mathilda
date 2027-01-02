### Worked examples

```mathematica
In[1]:= N[AiryBiZero[1]]
In[2]:= N[AiryBiZero[{1, 2, 3}]]
In[3]:= N[AiryBiZero[1], 30]
In[4]:= AiryBi[N[AiryBiZero[2], 30]] // Chop[#, 10^-28] &  (* It is a zero *)
In[5]:= N[AiryBiZero[1, -5]]  (* The first zero below -5 *)
In[6]:= AiryBiZero[4]  (* Exact calls stay symbolic *)
In[7]:= FindRoot[AiryBi[x], {x, -1.2}]  (* The same number by root finding *)
In[8]:= N[AiryBiZero[1000]]
In[9]:= -(3 Pi (4 1000 - 3)/8.)^(2/3)  (* The leading asymptotic term *)
In[10]:= N[{AiryBiZero[2], AiryAiZero[1], AiryBiZero[1]}]  (* The zeros of the two Airy functions alternate *)
```

### Notes

`AiryBiZero[k]` is the `k`-th zero of `AiryBi` on the negative real axis, counted from the origin. `AiryBiZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- `AiryBi` has further zeros in the complex plane, near the rays `Arg[z] = Pi/3` and `-Pi/3`. They are not covered by this function.
- See also: `AiryBi`, `AiryBiPrimeZero`, `AiryAiZero`.
