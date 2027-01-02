### Worked examples

```mathematica
In[1]:= N[AiryAiPrimeZero[1]]
In[2]:= N[AiryAiPrimeZero[{1, 2, 3}]]
In[3]:= N[AiryAiPrimeZero[1], 30]
In[4]:= AiryAiPrime[N[AiryAiPrimeZero[2], 30]] // Chop[#, 10^-28] &  (* It is a zero of the derivative *)
In[5]:= N[AiryAiPrimeZero[1, -5]]  (* The first zero below -5 *)
In[6]:= AiryAiPrimeZero[3]  (* Exact calls stay symbolic *)
In[7]:= AiryAi[N[AiryAiPrimeZero[1]]]  (* The largest value AiryAi takes on the real line *)
In[8]:= FindMaximum[AiryAi[x], {x, -1}]
In[9]:= N[AiryAiPrimeZero[1000]]
In[10]:= -(3 Pi (4 1000 - 3)/8.)^(2/3)  (* The leading asymptotic term *)
In[11]:= N[AiryAiZero[1]] < N[AiryAiPrimeZero[1]]  (* The zeros of the function and of its derivative alternate *)
```

### Notes

`AiryAiPrimeZero[k]` is the `k`-th zero of `AiryAiPrime` on the negative real axis, counted from the origin. These are the points where `AiryAi` has its maxima and minima. `AiryAiPrimeZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- The even states of a particle in the potential `Abs[x]` have energies proportional to these zeros, and the odd states to those of `AiryAi`.
- See also: `AiryAiPrime`, `AiryAiZero`, `AiryBiPrimeZero`.
