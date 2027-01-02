### Worked examples

```mathematica
In[1]:= CatalanNumber[5]  (* Binomial[10, 5]/6 *)
In[2]:= Table[CatalanNumber[n], {n, 0, 10}]
In[3]:= CatalanNumber[{3, 6, 9}]  (* Threads over lists *)
In[4]:= CatalanNumber[60]  (* Exact at any size *)
In[5]:= CatalanNumber[1/2]  (* Other exact numbers use the Gamma function continuation *)
In[6]:= CatalanNumber[2.5]
In[7]:= {CatalanNumber[-1], CatalanNumber[-2]}  (* Negative integers *)
In[8]:= Table[CatalanNumber[n + 1] == Sum[CatalanNumber[k] CatalanNumber[n - k], {k, 0, n}], {n, 0, 6}]  (* The convolution recurrence *)
In[9]:= Series[(1 - Sqrt[1 - 4 x])/(2 x), {x, 0, 5}]  (* The generating function has Catalan numbers as coefficients *)
In[10]:= CatalanNumber[n]  (* A symbolic index stays as it is *)
```

### Notes

- `CatalanNumber[n]` is `Binomial[2n, n]/(n + 1)`. It counts, among other things, the balanced strings of `n` pairs of brackets, the binary trees with `n` nodes, and the triangulations of a polygon with `n + 2` sides.
- For a number that is not a nonnegative integer the value is `4^n Gamma[n + 1/2]/(Sqrt[Pi] Gamma[n + 2])`. This is 0 at the integers below -1, and the limit -1/2 is used at -1.
- See also `Binomial`, `Gamma`, `Subfactorial`, `StirlingS2`.
