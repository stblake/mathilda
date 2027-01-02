### Worked examples

```mathematica
In[1]:= N[AiryAiZero[1]]
In[2]:= N[AiryAiZero[{1, 2, 3}]]
In[3]:= N[AiryAiZero[1], 40]
In[4]:= AiryAi[N[AiryAiZero[1], 30]] // Chop[#, 10^-28] &  (* It is a zero *)
In[5]:= N[AiryAiZero[1, -5]]  (* The first zero below -5 *)
In[6]:= AiryAiZero[5]  (* Exact calls stay symbolic *)
In[7]:= N[AiryAiZero[1000]]
In[8]:= -(3 Pi (4 1000 - 1)/8.)^(2/3)  (* The leading asymptotic term *)
In[9]:= N[AiryAiZero[10^25], 20]  (* A very large index *)
In[10]:= z1 = N[AiryAiZero[1]]; NIntegrate[AiryAi[x]^2, {x, z1, 2, 15}]
In[11]:= AiryAiPrime[z1]^2  (* The norm of a bound state in a linear potential *)
In[12]:= -N[AiryAiZero[1]] (1.0545718*^-34^2 1.6749275*^-27 9.80665^2/2)^(1/3)/1.60217663*^-31  (* Lowest level of a neutron bouncing in the Earth's gravity, in 10^-12 eV *)
```

### Notes

`AiryAiZero[k]` is the `k`-th zero of `AiryAi` on the negative real axis, counted from the origin. `AiryAiZero[k, x0]` is the `k`-th zero that is less than `x0`.

- An exact call stays symbolic; it is an exact name for the number. Use `N` for the value.
- The index must be an exact positive integer. `1.` is not accepted as an index.
- All these zeros are real, simple and negative.
- The energy levels of a particle above a hard floor in a uniform field are proportional to these zeros.
- See also: `AiryAi`, `AiryAiPrimeZero`, `AiryBiZero`, `BesselJZero`.
