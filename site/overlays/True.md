### Worked examples

```mathematica
In[1]:= {1 < 2, EvenQ[4], a === a}  (* Tests that succeed give True *)
In[2]:= {True && x, True || x, !True}  (* How the logical functions treat it *)
In[3]:= If[True, "yes", "no"]
In[4]:= Select[{3, 8, 5}, True &]
In[5]:= Count[PrimeQ[Range[20]], True]  (* Counting the tests that succeeded *)
In[6]:= Pick[{a, b, c}, {True, False, True}]
In[7]:= True || Print["not evaluated"]  (* Or stops at the first True *)
In[8]:= {TrueQ[x == 1], x == 1}  (* An undecided test is neither True nor False *)
In[9]:= Attributes[True]
```

### Notes

- `True` is a symbol without a value. Tests and comparisons give it, and `If`, `And`, `Or`, `Not`, `While`, `Select` and `/;` act on it.
- It is not a number: `True + 1` stays as it is. `Boole` converts it to 1.
- `If` and `/;` accept only the symbol `True` itself as success.
- Attributes: `Locked`, `Protected`, so it cannot be assigned or changed.
