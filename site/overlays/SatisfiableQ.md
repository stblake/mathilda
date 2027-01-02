### Worked examples

```mathematica
In[1]:= SatisfiableQ[p && !q]  (* True if some choice of values makes it True *)
In[2]:= SatisfiableQ[p && !p]
In[3]:= SatisfiableQ[(a || b) && (!a || c) && (!b || !c)]  (* A formula in conjunctive form *)
In[4]:= SatisfiableQ[(a || b) && (a || !b) && (!a || b) && (!a || !b)]  (* Each clause excludes one assignment, so none is left *)
In[5]:= Select[Tuples[{True, False}, 3], (#1 || #2) && (!#1 || #3) && (!#2 || !#3) & @@ # &]  (* The assignments that satisfy the first formula *)
In[6]:= SatisfiableQ[x > 1 && x < 0]  (* The comparisons are separate variables here, so the arithmetic is not seen *)
In[7]:= Reduce[x > 1 && x < 0, x, Reals]  (* Reduce looks at the numbers *)
In[8]:= differ[u_, v_] := Xor[u, v]; {SatisfiableQ[differ[a, b] && differ[b, c]], SatisfiableQ[differ[a, b] && differ[b, c] && differ[a, c]]}  (* Two colours are enough for a path but not for a triangle *)
In[9]:= SatisfiableQ[p && q, {p, q}]
In[10]:= TautologyQ[!(p && !p)]  (* An expression cannot be satisfied exactly when its negation is a tautology *)
In[11]:= Attributes[SatisfiableQ]
```

### Notes

- The variables are the largest parts that are not built from `And`, `Or`, `Not`, `Xor`, `Nand`, `Nor`, `Xnor`, `Implies` and `Equivalent`.
- `SatisfiableQ[bf, {a1, a2, ...}]` names the variables. The list should contain every variable of `bf`.
- The function says whether an assignment exists and does not show it. `BooleanTable`, or `Select` over `Tuples` as above, finds the assignments.
- At most 28 variables are accepted; with more the call stays unevaluated.
- Attributes: `Protected`.
