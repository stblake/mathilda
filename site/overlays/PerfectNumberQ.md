### Worked examples

```mathematica
In[1]:= PerfectNumberQ[28]  (* 1 + 2 + 4 + 7 + 14 is 28 *)
In[2]:= PerfectNumberQ[12]
In[3]:= Select[Range[10000], PerfectNumberQ]
In[4]:= Most[Divisors[496]]  (* The proper divisors of a perfect number *)
In[5]:= Total[Most[Divisors[496]]]
In[6]:= PerfectNumberQ[{5, 6, 7}]  (* Threads over lists *)
In[7]:= Table[PerfectNumberQ[2^(p - 1) (2^p - 1)], {p, {2, 3, 5, 7, 11, 13}}]  (* Perfect when 2^p - 1 is prime, and 2^11 - 1 is not *)
In[8]:= PerfectNumberQ[2^60 (2^61 - 1)]
In[9]:= DivisorSigma[1, 8128] == 2 8128  (* The definition *)
In[10]:= {PerfectNumberQ[-6], PerfectNumberQ[6.], PerfectNumberQ[x]}  (* False for anything that is not a positive integer *)
```

### Notes

- A perfect number is a positive integer equal to the sum of its proper divisors. The even ones are `2^(p-1) (2^p - 1)` with `2^p - 1` prime. No odd one is known.
- Symbols and real numbers give `False`, not an unevaluated call.
- See also `DivisorSigma`, `Divisors`, `DivisorSum`, `PrimeQ`.
