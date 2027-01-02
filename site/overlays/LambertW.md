### Worked examples

```mathematica
In[1]:= LambertW[z]  (* Another name for ProductLog *)
In[2]:= LambertW[1.]
In[3]:= w = LambertW[2.]; w Exp[w]  (* The defining equation *)
In[4]:= {LambertW[0], LambertW[E], LambertW[-1/E]}  (* Exact values *)
In[5]:= LambertW[-1, -0.1]  (* The other real branch, for -1/E <= z < 0 *)
In[6]:= LambertW[1, 1.]  (* A complex branch *)
In[7]:= N[LambertW[1], 30]
In[8]:= LambertW[{0.5, 1., 2.}]
In[9]:= D[LambertW[x], x]
In[10]:= Series[LambertW[x], {x, 0, 5}]
In[11]:= Solve[x E^x == 3, x]
In[12]:= -LambertW[-2. Exp[-2.]]/2  (* Share of a population that escapes an epidemic with reproduction number 2 *)
```

### Notes

`LambertW[z]` is the principal solution `w` of `w Exp[w] == z`, and `LambertW[k, z]` is the solution on branch `k`. It is an alias: every call is rewritten to `ProductLog`, and results are printed with that name.

- The principal branch is real for `z >= -1/E`. Branch -1 is real for `-1/E <= z < 0`. All other branches are complex.
- The function inverts equations that mix a variable with its exponential or logarithm, such as `x^x == a` or `x + Exp[x] == a`.
- See also: `ProductLog`, `Solve`.
