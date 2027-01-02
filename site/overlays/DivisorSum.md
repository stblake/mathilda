### Worked examples

```mathematica
In[1]:= DivisorSum[12, # &]  (* 1 + 2 + 3 + 4 + 6 + 12 *)
In[2]:= DivisorSum[12, f]  (* The function is applied to each divisor *)
In[3]:= DivisorSum[12, #^2 &] == DivisorSigma[2, 12]
In[4]:= DivisorSum[12, 1 &]  (* The number of divisors *)
In[5]:= DivisorSum[12, # &, OddQ]  (* Only the divisors that pass a test *)
In[6]:= DivisorSum[28, # &, # < 28 &]  (* The proper divisors of a perfect number add up to it *)
In[7]:= DivisorSum[360, EulerPhi]  (* Gauss: the sum of EulerPhi over the divisors is n *)
In[8]:= Table[DivisorSum[n, MoebiusMu], {n, 1, 8}]  (* Zero except at n = 1 *)
In[9]:= DivisorSum[30, MoebiusMu[#] 30/# &] == EulerPhi[30]  (* Moebius inversion *)
In[10]:= DivisorSum[6, MoebiusMu[6/#] 2^# &]/6  (* Necklaces of 6 beads in 2 colours with no symmetry *)
In[11]:= DivisorSum[6, x^# &]
In[12]:= DivisorSum[n, f]  (* Needs an explicit positive integer, so this stays as it is *)
```

### Notes

- `DivisorSum[n, form]` is `Sum[form[d], {d, Divisors[n]}]`. `DivisorSum[n, form, cond]` keeps the divisors `d` for which `cond[d]` is exactly `True`; when none passes the result is 0.
- `n` must be a positive integer. It is not `Listable`; use `Table` or `Map` for several values of `n`.
- See also `Divisors`, `DivisorSigma`, `MoebiusMu`, `EulerPhi`.
