### Worked examples

```mathematica
In[1]:= {2 < 3, 5 < 5, 3 < 2}
In[2]:= x < 2  (* It stays as it is while x has no value *)
In[3]:= {1 < 2 < 3, 1 < 3 < 2}  (* A chain holds if every neighbouring pair does *)
In[4]:= {1 < 2 < x < 3, 5 < 4 < x}  (* Pairs that are certainly true are dropped, and one false pair settles the chain *)
In[5]:= {FullForm[Hold[a < b < c]], FullForm[Hold[a < b <= c]]}  (* Equal operators make one Less, mixed ones an Inequality *)
In[6]:= Pi < 22/7  (* Exact constants are compared by value *)
In[7]:= 10^30 < 10^30 + 1  (* Large integers are compared exactly *)
In[8]:= -Infinity < 0 < Infinity
In[9]:= Less @@ {1, 3, 7, 8}  (* Testing that a list increases *)
In[10]:= Split[{1, 2, 3, 1, 2, 5}, Less]  (* Cutting a list into increasing runs *)
In[11]:= Quiet[Check[2 I < 3, "no order"]]  (* Complex numbers have no order: Less::nord *)
In[12]:= Cases[{4, 1, 9, 2}, n_ /; n < 3]
In[13]:= Reduce[x^2 < 4, x, Reals]
In[14]:= !(x < 3)  (* The negation is rewritten *)
```

### Notes

- `a < b` is `Less[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known. Strings and lists have no `<` order; use `Order` or `Sort` for those.
- `Less[]` and `Less[x]` are `True`. Any comparison with `Indeterminate` is `False`.
- Machine reals that differ only in the last few bits count as equal, so neither is less than the other.
- Attributes: `Protected`.
