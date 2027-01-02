### Worked examples

```mathematica
In[1]:= {2 <= 2, 3 <= 2, 2 <= 3}  (* Equality is enough *)
In[2]:= x <= 5  (* It stays as it is while x has no value *)
In[3]:= {1 <= 1 <= 2, 1 <= 3 <= 2}  (* A chain holds if every neighbouring pair does *)
In[4]:= Sqrt[2] + Sqrt[3] <= Sqrt[5 + 2 Sqrt[6]]  (* The two sides are equal, which is proved exactly *)
In[5]:= 0.1 + 0.2 <= 0.3  (* The sum is larger in its last bit, which the comparison ignores *)
In[6]:= Inequality[0, LessEqual, x, Less, 1]  (* A half-open interval mixes two operators *)
In[7]:= 0 <= x < 1 /. {{x -> 0}, {x -> 1}}  (* The left end belongs to it, the right end does not *)
In[8]:= TakeWhile[{1, 2, 3, 2, 1}, # <= 2 &]
In[9]:= Split[{1, 1, 4, 2, 2, 5}, LessEqual]  (* Cutting a list into runs that do not decrease *)
In[10]:= !(x <= 3)  (* The negation is rewritten *)
In[11]:= Integrate[Boole[x^2 + y^2 <= 1], {x, -1, 1}, {y, -1, 1}]  (* The area of a disk given by an inequality *)
In[12]:= LessEqual @@ {1, 1, 2, 3}
```

### Notes

- `a <= b` is `LessEqual[a, b]`. It gives `True` or `False` when both sides are real numbers or exact real constants, and stays unevaluated when the order is not known. `x <= x` stays too, because `x` might not be a real number.
- `a <= b <= c` is `LessEqual[a, b, c]` and holds if every neighbouring pair does.
- A number that is not real issues `LessEqual::nord`. Any comparison with `Indeterminate` is `False`.
- Attributes: `Protected`.
