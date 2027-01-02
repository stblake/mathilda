### Worked examples

```mathematica
In[1]:= {2 < 1, OddQ[4], a === b}  (* Tests that fail give False *)
In[2]:= {False && x, False || x, !False}  (* How the logical functions treat it *)
In[3]:= If[False, "yes", "no"]
In[4]:= {If[False, 1]}  (* Without a third argument the value is Null *)
In[5]:= False && Print["not evaluated"]  (* And stops at the first False *)
In[6]:= Position[{True, False, True, False}, False]
In[7]:= x = 5; While[x > 3, x--]; x  (* A loop ends when its test is no longer True *)
In[8]:= {IntegerQ[y], y > 0}  (* Functions ending in Q answer False for a symbol; a comparison waits *)
In[9]:= Attributes[False]
```

### Notes

- `False` is a symbol without a value. Tests and comparisons give it, and `If`, `And`, `Or`, `Not`, `While`, `Select` and `/;` act on it.
- It is not a number. `Boole` converts it to 0.
- A test that cannot be decided stays unevaluated and is not `False`. `TrueQ` turns such a test into `False`.
- Attributes: `Locked`, `Protected`, so it cannot be assigned or changed.
