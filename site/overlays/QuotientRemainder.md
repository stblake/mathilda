---
status: Stable
---
### Worked examples

```mathematica
In[1]:= QuotientRemainder[17, 5]
Out[1]= {3, 2}
```

```mathematica
In[1]:= QuotientRemainder[-17, 5]
Out[1]= {-4, 3}
```

```mathematica
In[1]:= QuotientRemainder[17, -5]
Out[1]= {-4, -3}
```

```mathematica
In[4]:= QuotientRemainder[7/2, 2/3]  (* rational numbers: an integer quotient and an exact remainder *)
In[5]:= QuotientRemainder[10, Pi]  (* exact constants *)
In[6]:= QuotientRemainder[7.5, 2]  (* machine numbers *)
In[7]:= QuotientRemainder[{10, 11, 12}, 4]  (* threads over lists, one pair for each element *)
In[8]:= QuotientRemainder[7 + 3 I, 2]  (* Gaussian integers: the quotient is rounded to the nearest one *)
In[9]:= NestWhileList[QuotientRemainder[#[[1]], 2] &, QuotientRemainder[13, 2], #[[1]] > 0 &][[All, 2]]  (* the remainders are the binary digits of 13, last digit first *)
```

### Notes

`QuotientRemainder[m, n]` returns the quotient and remainder together as
`{Quotient[m, n], Mod[m, n]}`. Because the quotient is floored and the remainder
takes the sign of the divisor `n`, the two always reconstruct the dividend:
`n q + r == m`. So `QuotientRemainder[-17, 5] = {-4, 3}` (a non-negative
remainder) while `QuotientRemainder[17, -5] = {-4, -3}` (a non-positive one).
