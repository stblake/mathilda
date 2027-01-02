### Worked examples

```mathematica
In[1]:= {3 >= 2, 2 >= 2, 2 >= 5}  (* Equality is enough *)
In[2]:= x >= 1  (* It stays as it is while x has no value *)
In[3]:= {5, 5, 4} /. {a_, b_, c_} :> {a >= b >= c, a > b > c}  (* The chain with >= allows equal neighbours *)
In[4]:= x >= 4 >= 5  (* One false pair settles the chain, whatever x is *)
In[5]:= Sqrt[5 + 2 Sqrt[6]] >= Sqrt[2] + Sqrt[3]  (* The two sides are equal, which is proved exactly *)
In[6]:= 0.3 >= 0.1 + 0.2  (* The sum is larger in its last bit, which the comparison ignores *)
In[7]:= Pick[{"ann", "bob", "cy"}, Thread[{71, 49, 50} >= 50]]  (* Scores that reach a mark *)
In[8]:= Count[Range[10], n_ /; n >= 7]
In[9]:= !(x >= 3)  (* The negation is rewritten *)
In[10]:= Reduce[2 x + 1 >= 7, x]
In[11]:= Resolve[ForAll[x, x^2 >= 0], Reals]
In[12]:= GreaterEqual @@ {9, 7, 7, 2}  (* Testing that a list does not increase *)
```

### Notes

- `a >= b` is `GreaterEqual[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known. `x >= x` stays too, because `x` might not be a real number.
- `a >= b >= c` is `GreaterEqual[a, b, c]` and holds if every neighbouring pair does.
- A number that is not real issues `GreaterEqual::nord`. Any comparison with `Indeterminate` is `False`.
- Attributes: `Protected`.
