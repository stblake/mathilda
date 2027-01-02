### Worked examples

```mathematica
In[1]:= N[AiryBiPrimeZero[1]]
In[2]:= N[AiryBiPrimeZero[{1, 2, 3}]]
In[3]:= N[AiryBiPrimeZero[1], 30]
In[4]:= AiryBiPrime[N[AiryBiPrimeZero[2], 30]] // Chop[#, 10^-28] &  (* It is a zero of the derivative *)
In[5]:= N[AiryBiPrimeZero[2, -5]]  (* The second zero below -5 *)
In[6]:= AiryBiPrimeZero[2]  (* Exact calls stay symbolic *)
In[7]:= AiryBi[N[AiryBiPrimeZero[1]]]  (* The first minimum of AiryBi to the left of the origin *)
In[8]:= FindMinimum[AiryBi[x], {x, -2.2}]
In[9]:= N[AiryBiPrimeZero[1000]]
In[10]:= -(3 Pi (4 1000 - 1)/8.)^(2/3)  (* The leading asymptotic term *)
```

### Notes

`AiryBiPrimeZero[k]` is the `k`-th zero of `AiryBiPrime` on the negative real axis, counted from the origin. These are the points where `AiryBi` has its maxima and minima. `AiryBiPrimeZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- `AiryBiPrime` has further zeros in the complex plane, near the rays `Arg[z] = Pi/3` and `-Pi/3`. They are not covered by this function.
- See also: `AiryBiPrime`, `AiryBiZero`, `AiryAiPrimeZero`.
