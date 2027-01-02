### Worked examples

```mathematica
In[1]:= StirlingS2[4, 2]  (* Ways to split 4 objects into 2 nonempty groups *)
In[2]:= Table[StirlingS2[n, k], {n, 0, 5}, {k, 0, 5}]
In[3]:= Sum[StirlingS2[5, k], {k, 0, 5}]  (* All partitions of a set of 5: a Bell number *)
In[4]:= StirlingS2[10, 2] == 2^9 - 1
In[5]:= Expand[Sum[StirlingS2[3, k] FactorialPower[x, k], {k, 0, 3}]]  (* Powers written in falling factorials *)
In[6]:= 3! StirlingS2[5, 3]  (* The number of functions from a set of 5 onto a set of 3 *)
In[7]:= StirlingS2[50, 10]  (* Exact beyond 64 bits *)
In[8]:= StirlingS2[{4, 5, 6}, 3]  (* Threads over lists *)
In[9]:= {StirlingS2[3, 5], StirlingS2[0, 0], StirlingS2[3, 0]}  (* Edge cases *)
In[10]:= StirlingS2[n, 2]  (* A symbolic index stays as it is *)
```

### Notes

- `StirlingS2[n, k]` counts the partitions of a set of `n` elements into `k` nonempty subsets. The order of the subsets does not matter; multiply by `k!` when it does.
- Both arguments must be nonnegative integers. Anything else stays unevaluated.
- See also `StirlingS1`, `Binomial`, `FactorialPower`.
