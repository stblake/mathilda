### Worked examples

```mathematica
In[1]:= StirlingS1[5, 2]  (* The sign is (-1)^(n - k) *)
In[2]:= Table[StirlingS1[n, k], {n, 0, 4}, {k, 0, 4}]  (* The start of the triangle *)
In[3]:= Expand[x (x - 1) (x - 2) (x - 3)]  (* The coefficients of a falling factorial are the row n = 4 *)
In[4]:= Sum[StirlingS1[4, k] x^k, {k, 0, 4}]
In[5]:= Sum[Abs[StirlingS1[6, k]], {k, 0, 6}] == 6!  (* Without signs they count permutations by number of cycles *)
In[6]:= Abs[StirlingS1[10, 1]] == 9!  (* The permutations that are a single cycle *)
In[7]:= StirlingS1[30, 5]  (* Exact beyond 64 bits *)
In[8]:= StirlingS1[6, {1, 2, 3}]  (* Threads over lists *)
In[9]:= {StirlingS1[3, 5], StirlingS1[0, 0], StirlingS1[3, 0]}  (* Edge cases *)
In[10]:= Table[StirlingS1[i, j], {i, 0, 4}, {j, 0, 4}] . Table[StirlingS2[i, j], {i, 0, 4}, {j, 0, 4}]  (* The two kinds are inverse matrices *)
In[11]:= StirlingS1[n, 2]  (* A symbolic index stays as it is *)
```

### Notes

- `StirlingS1[n, k]` is the coefficient of `x^k` in `x (x - 1) ... (x - n + 1)`. Its absolute value is the number of permutations of `n` objects that have exactly `k` cycles.
- Both arguments must be nonnegative integers. Anything else stays unevaluated.
- See also `StirlingS2`, `FactorialPower`, `Factorial`.
