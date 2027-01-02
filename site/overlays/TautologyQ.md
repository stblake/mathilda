### Worked examples

```mathematica
In[1]:= TautologyQ[p || !p]
In[2]:= TautologyQ[p || q]  (* False means that some assignment makes it False *)
In[3]:= TautologyQ[Implies[p && Implies[p, q], q]]  (* Modus ponens *)
In[4]:= TautologyQ[Equivalent[!(p && q), !p || !q]]  (* The law of De Morgan *)
In[5]:= TautologyQ[Equivalent[p && (q || r), (p && q) || (p && r)]]  (* Checking a distributive law *)
In[6]:= TautologyQ[Implies[Implies[p, q], Implies[q, p]]]  (* A converse does not follow *)
In[7]:= TautologyQ[f[x] || !f[x]]  (* Any part that is not a connective counts as a variable *)
In[8]:= TautologyQ[x > 1 || x < 2]  (* The two comparisons are separate variables here, so the arithmetic is not seen *)
In[9]:= Simplify[x > 1 || x < 2]
In[10]:= TautologyQ[p || !p || q, {p, q}]
In[11]:= SatisfiableQ[!(p || !p)]  (* A tautology is an expression whose negation cannot be satisfied *)
In[12]:= Attributes[TautologyQ]
```

### Notes

- `TautologyQ[bf]` is `True` if `bf` is `True` for every assignment of `True` and `False` to its variables.
- The variables are the largest parts that are not built from `And`, `Or`, `Not`, `Xor`, `Nand`, `Nor`, `Xnor`, `Implies` and `Equivalent`.
- `TautologyQ[bf, {a1, a2, ...}]` names the variables. If `bf` contains anything else, the answer is `False`.
- At most 28 variables are accepted; with more the call stays unevaluated.
- Attributes: `Protected`.
