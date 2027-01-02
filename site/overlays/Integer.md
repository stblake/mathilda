### Worked examples

```mathematica
In[1]:= Head[42]  (* The head of every integer *)
In[2]:= Head[2^100]  (* Large integers have the same head *)
In[3]:= Cases[{1, 2.5, x, 3/2, -4}, _Integer]  (* Select the integers in a list *)
In[4]:= f[n_Integer] := n^2; {f[3], f[3.], f[x]}  (* A definition for integers only *)
In[5]:= x^3 + x^(1/2) /. x^n_Integer -> y[n]  (* Replace integer powers only *)
In[6]:= c = Compile[{{n, _Integer}}, n^2 + 1]; c[100]  (* The type of an argument of a compiled function *)
```

### Notes

`Integer` is the head of integers, whatever their size. It is used in patterns: `_Integer` matches an explicit integer. A symbol never matches, even
if it is assumed to be an integer. The domain of integers, for use in `Element` and `Solve`, is `Integers`.

To convert a number to an integer use `Round`, `Floor`, `Ceiling` or `IntegerPart`.
