### Worked examples

```mathematica
In[1]:= KroneckerSymbol[2, 7]  (* 2 is a square mod 7, since 3^2 = 9 *)
In[2]:= Table[KroneckerSymbol[a, 7], {a, 0, 6}]  (* 0 for a multiple, 1 for a square, -1 otherwise *)
In[3]:= Union[Mod[Range[6]^2, 7]]  (* The squares mod 7 *)
In[4]:= KroneckerSymbol[5, {2, 3, 4, 6}]  (* The second argument may be even *)
In[5]:= KroneckerSymbol[-3, -5]  (* Or negative *)
In[6]:= Table[KroneckerSymbol[a, 2], {a, 1, 8}]  (* At 2 it depends on a mod 8 *)
In[7]:= {KroneckerSymbol[1, 0], KroneckerSymbol[2, 0]}  (* At 0 it is 1 only for 1 and -1 *)
In[8]:= With[{p = 101, q = 103}, KroneckerSymbol[p, q] == KroneckerSymbol[q, p]]  (* Quadratic reciprocity, as 101 is 1 mod 4 *)
In[9]:= Mod[3^((101 - 1)/2) - KroneckerSymbol[3, 101], 101]  (* Zero by the criterion of Euler *)
In[10]:= Select[Prime[Range[12]], KroneckerSymbol[-4, #] == 1 &]  (* Odd primes that are a sum of two squares *)
In[11]:= KroneckerSymbol[10^40 + 1, 10^30 + 57]
In[12]:= KroneckerSymbol[a, 7]  (* A symbolic argument stays as it is *)
```

### Notes

- For an odd prime `p`, `KroneckerSymbol[a, p]` is 1 when `a` is a nonzero square modulo `p`, -1 when it is not a square, and 0 when `p` divides `a`. It extends to all integers by multiplicativity.
- For a composite second argument the value 1 does not mean that `a` is a square.
- `JacobiSymbol` is computed by the same code and gives the same values on all integers.
- See also `JacobiSymbol`, `PowerMod`, `MoebiusMu`.
