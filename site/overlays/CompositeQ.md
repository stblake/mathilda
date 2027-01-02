### Worked examples

```mathematica
In[1]:= CompositeQ[91]  (* 91 is 7*13 *)
In[2]:= CompositeQ[97]  (* A prime *)
In[3]:= {CompositeQ[0], CompositeQ[1]}  (* Neither prime nor composite *)
In[4]:= Select[Range[30], CompositeQ]
In[5]:= CompositeQ[{4, 5, 6, 7}]  (* Threads over lists *)
In[6]:= CompositeQ[2^67 - 1]  (* Decided without finding the factors *)
In[7]:= CompositeQ[-4]  (* The sign does not matter *)
In[8]:= {CompositeQ[4.], CompositeQ[x]}  (* False for anything that is not an exact integer *)
In[9]:= Count[Range[1000], _?CompositeQ] == 1000 - PrimePi[1000] - 1
In[10]:= Table[CompositeQ[2^2^n + 1], {n, 0, 6}]  (* Fermat numbers are prime up to n = 4 *)
In[11]:= SelectFirst[Range[100], CompositeQ[#^2 + # + 41] &]  (* First failure of a famous prime formula *)
```

### Notes

- `CompositeQ[n]` is `True` when `n` is an integer with `|n| > 1` that is not prime. Every other expression gives `False`, so a symbol gives `False` rather than staying symbolic.
- `CompositeQ` is not the negation of `PrimeQ`: both are `False` at 0, 1 and -1.
- Only ordinary integers are tested; a Gaussian integer with a nonzero imaginary part gives `False`.
- See also `PrimeQ`, `PrimeOmega`, `FactorInteger`.
