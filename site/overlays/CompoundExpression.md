### Worked examples

```mathematica
In[1]:= a = 2; b = 3; a + b  (* The value is that of the last expression *)
In[2]:= {t = 1; t + 1, t}  (* The steps run from left to right, and the assignment stays in force *)
In[3]:= FullForm[Hold[a; b;]]  (* A trailing semicolon adds Null as the last element *)
In[4]:= {x = 7;, x}  (* That is why such an input has no value to show, although it ran *)
In[5]:= h[n_] := (If[n < 0, Return["negative"]]; "the rest ran"); {h[-1], h[1]}  (* Return stops the sequence *)
In[6]:= Catch[log = {}; AppendTo[log, 1]; Throw[log]; AppendTo[log, 2]]  (* Throw leaves it too: the last step never runs *)
In[7]:= k = 0; Label[top]; k++; If[k < 4, Goto[top]]; k  (* Goto continues after the matching Label of the same sequence *)
In[8]:= f[x_] := x + 1; x^2; f[10]  (* The semicolon binds more loosely than an assignment *)
In[9]:= g[x_] := (y = 2 x; y + 1); g[5]  (* So a body of several steps needs parentheses *)
In[10]:= CompoundExpression[]
In[11]:= Attributes[CompoundExpression]
```

### Notes

- `e1; e2; ...` evaluates each expression in turn and gives the value of the last one. The other values are discarded; only their side effects remain.
- `;` has the lowest precedence of the common operators. `f[x_] := a; b` is the definition `f[x_] := a` followed by `b`.
- `e;` is `CompoundExpression[e, Null]`. A `Null` result is not displayed in an interactive session.
- `Return`, `Break`, `Continue`, `Throw` and `Abort` end the sequence at once and are passed to the construct that handles them. `Goto[tag]` continues after the `Label[tag]` of this sequence, or of an enclosing one.
- Attributes: `HoldAll`, `Protected`.
