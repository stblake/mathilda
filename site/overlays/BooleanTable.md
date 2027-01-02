### Worked examples

```mathematica
In[1]:= BooleanTable[a && b, {a, b}]  (* The values for True True, True False, False True, False False *)
In[2]:= BooleanTable[a && b]  (* Without a list, the variables of the expression are used in sorted order *)
In[3]:= {BooleanTable[Implies[a, b], {a, b}], BooleanTable[Implies[a, b], {b, a}]}  (* The order of the variables sets the order of the rows *)
In[4]:= Transpose[{Tuples[{True, False}, 2], BooleanTable[Xor[a, b], {a, b}]}]  (* Each assignment next to its value *)
In[5]:= BooleanTable[{a, b, a && b, a || b}, {a, b}]  (* With a list as the expression every row can show the inputs too *)
In[6]:= Boole[BooleanTable[Xor[a, b, c], {a, b, c}]]
In[7]:= BooleanTable[If[a, 1, x^2], {a}]  (* The expression need not be a logical one *)
In[8]:= e = p && !q; BooleanTable[e, {p, q}]  (* A stored expression needs the explicit variable list, because the argument is held *)
In[9]:= Pick[Tuples[{True, False}, 3], BooleanTable[p && (q || r), {p, q, r}]]  (* The assignments that make an expression True *)
In[10]:= Count[BooleanTable[(p || q) && (q || r), {p, q, r}], True]  (* The number of satisfying assignments *)
In[11]:= BooleanTable[True, {}]
```

### Notes

- `BooleanTable[expr, {a1, ..., an}]` gives the 2^n values of `expr`, in the order of `Tuples[{True, False}, n]`: all variables `True` first, the last one changing fastest.
- `BooleanTable[expr]` takes the variables from the expression as written. They must be symbols; an expression such as `x > 0 && p` needs an explicit list, with `x > 0` replaced by a symbol.
- At most 20 variables are accepted; the result then has about a million elements.
- Attributes: `HoldAll`, `Protected`.
