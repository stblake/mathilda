### Worked examples

```mathematica
In[1]:= {3 > 2, 5 > 5, 2 > 3}
In[2]:= x > 2  (* It stays as it is while x has no value *)
In[3]:= x > 2 /. x -> 3
In[4]:= 4 > 3 > 1  (* A chain holds if every neighbouring pair does *)
In[5]:= {9 > 7 > x > 1, x > 1 > 2}  (* Pairs that are certainly true are dropped, and one false pair settles the chain *)
In[6]:= Pi > 3.14  (* Exact constants are compared by value *)
In[7]:= E^Pi > Pi^E
In[8]:= 0.1 + 0.2 > 0.3  (* Reals that differ only in the last few bits count as equal *)
In[9]:= Infinity > 10^100
In[10]:= Select[{5, 1, 8, 3}, # > 4 &]
In[11]:= Thread[{1, 5} > {2, 3}]  (* Lists are not compared element by element unless threaded *)
In[12]:= Sort[{3, 1, 2}, Greater]  (* As an ordering function: descending order *)
In[13]:= !(x > 3)  (* The negation is rewritten *)
In[14]:= Reduce[x^2 > 4, x, Reals]
```

### Notes

- `a > b` is `Greater[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known.
- `a > b > c` is `Greater[a, b, c]`. A chain with different operators, such as `a > b >= c`, is an `Inequality`.
- `Greater[]` and `Greater[x]` are `True`.
- A number that is not real issues `Greater::nord` and the comparison stays. Any comparison with `Indeterminate` is `False`.
- Attributes: `Protected`.
