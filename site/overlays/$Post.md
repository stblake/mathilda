### Worked examples

```mathematica
In[1]:= $Post = N; $Post[1/3]  (* For the input 1/3 the session evaluates 1/3 and then applies $Post to the value *)
In[2]:= $Post = (If[NumberQ[#], #, "not a number"] &); {$Post[2 + 2], $Post[x + 1]}  (* Any function of one argument will do *)
In[3]:= OwnValues[$Post]  (* The hook is an ordinary assignment *)
In[4]:= $Post =.; $Post[1/3]  (* Without a value it is an inert symbol, and the session skips the step *)
```

### Notes

- If `$Post` has a value, an interactive session evaluates `$Post[result]` after each evaluation. What comes out is both displayed and stored in `Out[n]`.
- The hook acts only in an interactive session. The examples above therefore write out the call that the session makes. The session itself looks like this:

```text
In[1]:= $Post = N
Out[1]= N

In[2]:= 1/3
Out[2]= 0.333333

In[3]:= Out[2] + 1
Out[3]= 1.33333

In[4]:= $Post =.

In[5]:= 1/3
Out[5]= 1/3
```

- The assignment passes through the new hook as well: `$Post = f` displays `f[f]` for a symbolic `f`.
- `$PrePrint` changes the display only and leaves `Out[n]` alone.
